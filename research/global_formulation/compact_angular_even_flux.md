# Joint quadratic flux in dimensions four, six and eight

The [proposed rows](compact_angular_even_flux.py) use the same original
normals, incenter, measurements, parent inequalities and 26 free feature
coefficients as the [four-face flux](compact_angular_quadratic_flux.md).
They apply to every compact hyperbolic Coxeter chamber of dimension nine
or ten and to the control in dimension eight. They add no variables.
The proof and generator await independent review.

Fix one future timelike incenter vector \(z\), set
\(\delta=-z^2,\ H(x)=-z\cdot x\), and suppress the common conic
multiplier divided by \(\sum_p H(p)^2\) over vertices. For each face
\(G\) with retaining set \(S\), use
\[
 f_i=-z\cdot n_i,\qquad C_S=(n_i\cdot n_j)_{i,j\in S}^{-1},
 \qquad e_S=f_S^\top C_S f_S,\qquad W_G=\delta+e_S .
\]
Here \(n_i\) are unit outward normals and \(e_\varnothing=0\).
The normalized projection of \(z\) lies inside \(G\), since projection
adds nonnegative multiples of the retaining normals and each remaining
original wall inequality stays strict. Put
\[
 (V_G,E_G,J_G,U_G)=\int_G^*(1,\eta,\eta^2,H^2),\qquad
 \eta=W_G/H^2\in(0,1].
\]
The integral includes the factor \(2/\omega_{\dim G}\) for unit sphere
area \(\omega\), with \(V_p=1\). Apply all comparisons before the common
scaling. Zero scaling also satisfies the homogeneous rows.

## One exterior identity in each even dimension

At \(G\) take a centered Gaussian of covariance \(C_S\). Write
\(\kappa_I(G)\) for the expectation of the product of its signs on
the coordinates in \(I\subseteq S\), including \(\kappa_\varnothing=1\).
If \(G\subseteq F\), write \(D(G,F)\) for the walls released from \(G\)
to reach \(F\). The exterior angle fraction satisfies
\[
 2^{|D(G,F)|}\beta(G,F)=
              \sum_{I\subseteq D(G,F),\ |I|\ {\rm even}}\kappa_I(G).
\]
Indeed the projected wall Gram has inverse \((C_S)_{D,D}\) by the
Schur complement, so the exterior cone probability is an orthant
probability. Expand the sign indicators and use central symmetry.
Every subset \(I\) determines one intermediate face by simplicity.

For even \(d\le8\), multiply the [exterior Euler identity](compact_angular_contraction.md)
on a \(d\)-face \(F\) by \(2^d\). Grouping the expanded signs by this
intermediate face gives
\[
 2^d=\sum_{\substack{A\subseteq F\\\dim A\ {\rm even}}} B(A),\qquad
 B(A)=\sum_{j\ {\rm even}}(-1)^{j/2}2^j
         \sum_{\substack{G\subseteq A\\\dim G=j}} V_G\kappa_{D(G,A)}(G).
\]
To invert the sum put \(a_0,a_2,a_4,a_6,a_8=1,-1,5,-61,1385\),
respectively. For \(r=2,4,6,8\) one has
\(\sum_{k\ {\rm even}}\binom r k a_k=0\). The interval between
any nonempty \(G\) and \(F\) is Boolean. Consequently
\(B(F)=\sum_{j\ {\rm even}}2^j a_{d-j} f_j(F)\), as can also be
checked by substituting and summing over the intermediate faces.

Define
\[
 \begin{split}
 C_j^d&=\sum_{\dim F=d} W_F f_j(F),\qquad
 D_d=\sum_{0\le j\le d,\ j\ {\rm even}}2^j a_{d-j} C_j^d,\\
 K_{jd}&=\sum_{G_j\subseteq F_d} V_G W_F\kappa_{D(G,F)}(G),\qquad
 M_d=K_{dd}=\sum_{\dim F=d}W_F V_F .
 \end{split}
\]
The [walk counts](compact_angular_near_walls.md) give each \(C_j^d\)
directly, with multiplicity \(\binom{m-j}{d-j}\) for a walk supported
on a face of dimension \(m\ge d\). The empty walk contributes \(\delta\).
Multiplication by \(W_F\) and summation yield
\[
 \begin{aligned}
 0&=-D_4+K_{04}-4K_{24}+16M_4,\\
 0&= D_6-K_{06}+4K_{26}-16K_{46}+64M_6,\\
 0&=-D_8+K_{08}-4K_{28}+16K_{48}-64K_{68}+256M_8 .
 \end{aligned}                                                     \tag{1}
\]
The second index of \(K\) here always denotes the dimension of the
larger face. All statements use the ambient wall angles and require
no Coxeter hypothesis for a proper face.

## Pricing a released set

All even sign expectations in (1) lie in \([0,1]\). For the lower bound
use induction on the size of the sign set for every positive definite
Gaussian precision matrix with nonpositive off-diagonal entries. The
inverse is entrywise nonnegative. Standardize the coordinates and replace
one tested variable \(X_i\) by
\(X_i(t)=tX_i+\sqrt{1-t^2}\,Y\) with independent standard Gaussian \(Y\).
At zero the expectation vanishes. As in the
[four-sign calculation](compact_angular_quartet_charge.md), differentiation
of the Gaussian density and integration on the sign regions give
\[
 \frac{d}{dt}\kappa_I(t)=
 \sum_{j\in I-\{i\}}\frac{2k_{ij}}{\pi\sqrt{1-t^2 k_{ij}^2}}\,
 \mathbb E\left[\prod_{\ell\in I-\{i,j\}}\operatorname{sgn}X_\ell
                  \ \middle|\ X_i(t)=X_j=0\right],
\]
where \(k_{ij}\) is the original correlation. For \(0\le t<1\) this
conditioning deletes \(j\) from the precision and adds
\(t^2/(1-t^2)\) to its \(i\)-diagonal. The remaining sign set need
not test every coordinate. The induction hypothesis applies, so the
derivative is nonnegative. Continuity gives the endpoint.

Use \(Q_q(S)=\sum_{|I|=q}\kappa_I\), with \(Q_0=1\). Odd sign sets
on any independent component vanish. Thus the generating polynomial
of the \(Q_q\)'s factors over component occurrences. For a fixed
connected type \(T\) of rank \(r\), let \(b_q\) be the sum of exterior
fractions from releasing \(q\) walls. These are the exact
[inverse angle sums](compact_angular_contraction.md) on \(T\). Summing
the orthant expansion gives the triangular recursion
\[
 Q_q(T)=2^q b_q-\sum_{j<q,\ j\ {\rm even}}
                           \binom{r-j}{q-j} Q_j(T).
\]
An isolated dihedral of label \(m\ge5\) uses \(Q_2=1-2/m\in[3/5,1]\).
The coefficient of \(\delta\) in the sum of \(\kappa_I W_{S-I}\)
over \(q\)-sets is \(Q_q(S)\), where \(W_{S-I}=\delta+e_{S-I}\).
Each occurrence of \(T\) contributes the quadratic form
\[
 \sum_{j\ {\rm even}} Q_{q-j}(S-T)\!
                     \sum_{I\subseteq T,\ |I|=j}\kappa_I e_{T-I}
                                                                    \tag{2}
\]
on its own heights. Here \(S-T\) removes just that occurrence.

Use the original nonnegative wall height vector on each fixed
component and one coordinate \(\sqrt{e_T}\) on each pooled dihedral.
In the latter case any nonzero term of (2) keeps all or none of that
component. For fixed types the coefficients of \(e_{T-I}\) are the
[padded principal inverses](compact_angular_walks.md). For every matrix
entry optimize the inner sum in (2) over the individual sign intervals
with the exact total \(Q_j(T)\). For \(j=2,4\) in rank at most eight
use the [quartet intervals](compact_angular_quartet_charge.md). For
other positive \(j\) use \([0,1]\). Fill the intervals from their
lower endpoints in decreasing order of the coefficient to maximize,
in increasing order to minimize. The exchange of any mass from a
smaller to a larger coefficient cannot decrease the value. All
factors in (2) are nonnegative, so lower bounds can be multiplied
together, as can upper bounds. Use upper bounds for positive terms
and lower bounds for subtractions. Round matrix bounds outwards on
a grid of step \(10^{-10}\).

For each chosen triple \((\tau_4,\tau_6,\tau_8)\) of nonnegative
coefficients, sum the three lines of (1) with these multipliers.
Use the existing [quartet upper price](compact_angular_quartet_charge.md)
for \(\tau_4K_{04}\). At a vertex, add the bounds on the terms
\(\tau_8K_{08}-\tau_6K_{06}\) before taking maxima. Over all full
types with \(c\) components maximize the scalar coefficient of
\(\delta\), and for each \(T\) present maximize each matrix entry
for one occurrence at fixed \((c,T)\). All products of heights are
nonnegative. The vertex wall columns evaluate these entries with
factor two off the diagonal, using the energy column for the pooled
coordinate. The total weight \(\delta\) at these vertices is exactly
\[
 \sum_T\left(\frac{\mathrm{copies}_{c,T}}c-
                         \mathrm{energy}_{c,T}\right),
\]
since \(H(p)^2=\delta+\sum_{T\subset S}e_T\) at each vertex.
The maxima range over every retaining type of the given rank.

## Eliminate the weighted volumes from the top down

For a \(d\)-face \(F\) put \(R_F=U_F-W_F V_F\ge0\). If \(G\) has
codimension two in \(F\), write \(\mathcal L_{GF}\) for the sum of
the products of successive outward derivatives of \(H\) along
the two flags. As in the [four-face computation](compact_angular_quadratic_flux.md),
the derivatives are constant and positive. On \(F\),
\(\operatorname{div}(H\nabla H)=(d+1)H^2-W_F\), and on each facet
\(\Delta H=(d-1)H\). Apply the divergence theorem twice and use
\(\omega_d/\omega_{d-2}=2\pi/(d-1)\) to get
\[
 W_F V_F=\frac1{2\pi d}\sum_{G_{d-2}\subset F}\mathcal L_{GF} V_G
                           -\frac{d+1}{d}R_F .                    \tag{3}
\]
At \(G\), the release of \(i,j\in S\) has
\[
 x_i=(C_S f)_i/\sqrt{(C_S)_{ii}},\qquad
 k=\frac{(C_S)_{ij}}{\sqrt{(C_S)_{ii}(C_S)_{jj}}},\qquad
 \mathcal L_{ij}=\frac{2x_i x_j-k(x_i^2+x_j^2)}{\sqrt{1-k^2}} .
\]
The factor \(1/(2\pi d)\) in (3) always refers to the larger face.

Process dimensions \(8,6,4,2\) in this order. For a retaining type
\(S\) of a \(d\)-face, let \(p_{d+2}(S-ij)\) be the incoming
nonnegative flux coefficient from the preceding step. Start with
no incoming terms and \(\lambda_8=b_8=0\). In each lower dimension
find an upper price
\[
 \sum_{i<j}p_{d+2}(S-ij)\mathcal L_{ij}
 +2^d\!\!\sum_{\substack{l\in\{4,6,8\}\\l>d}}\!
       (-1)^{(l-d)/2}\tau_l\sum_{|I|=l-d}\kappa_I W_{S-I}
 \ \le\ \lambda_d(S)e_S+b_d(S)\delta .                          \tag{4}
\]
In the first sum split the surviving diagram after deleting the two
actual nodes and include all singleton components. Bound the sign
terms by (2). For the flux use the same matrix enclosures as in the
four-face calculation. In a fixed component use upper rows for
the positive numerator and lower rows for the subtracted part,
respectively divided by lower and upper bounds on the sine.
Across components the flux is \(2x_i x_j\). On a pooled dihedral
\(x_i\le\sqrt{e_T}\) and its internal pair has
\(\mathcal L_{ij}\le\sin(\pi/5)e_T\). These estimates apply to
nonnegative incoming prices since all true flag products are positive.

Write \(B\) for the resulting upper matrix and \(M^-,M^+\) for the
entrywise lower and upper energy matrices in the same coordinates.
Use the exact positive definiteness test
\[
 \lambda M^- -B\succ0\quad(\lambda\ge0),\qquad
 \lambda M^+ -B\succ0\quad(\lambda<0).
\]
The heights are nonnegative, which justifies the entrywise estimates.
The matrices use outward rounding at step \(10^{-10}\).
Both energy bounds are checked positive definite, and the returned
price on the \(10^{-6}\) grid is checked directly by fraction-free
positive pivots. Only the upper triangle is stored. The test order
is at most \(n-2\le8\).

For \(d\ge4\), add the \(2^d\tau_d W_F\) term to (4) and write
\(h=2^d\tau_d+\lambda_d(S)\). After multiplication by \(V_F\)
the bound becomes \(hW_F V_F+(b_d-\lambda_d)\delta V_F\).
Use \(W_F\ge m_S\delta\) from the common
[contact floors](compact_angular_shared_height.md), with one plus
the sum of all retaining component costs for \(m_S\).
If \(h<0\), pay \(hW_FV_F\) by \(hm_S\delta V_F\).
For \(h>0\), apply (3). Accordingly
\[
 p_d(S)=\frac{\max(h,0)}{2\pi d}
\]
may be rounded upward using the lower enclosure of \(\pi\) since
the flux is nonnegative. For the remaining subtraction of
\(\max(h,0)(d+1)R_F/d\) use either zero or the lower bound
\[
 R_F\ge m_S\delta\left[\frac{2}{t}(V_F-E_F)
                                     -\frac{E_F-J_F}{t^2}\right],
 \qquad t\in\{1,3/4,1/2,1/3\}.
\]
This follows by integrating \((1-\eta)/\eta\), first lowering its
nonnegative multiplier \(W_F\) and then using the tangent to \(1/\eta\).
Taking the positive part only after adding the contributions from
different dimensions retains their cancellations.

At polygons set \(a_c=\max_{|S|_{\rm comp}=c}\lambda_2(S)\).
The right side of (4) is bounded by
\[
 a_c W_G+\big[b_2(S)-\lambda_2(S)
                        -(a_c-\lambda_2(S))m_S\big]\delta .
\]
Multiply by \(V_G\) and use the [corner area formula](compact_angular_weighted_four.md)
\(W_G V_G=\sum_{p\in G} W_G(\beta_{p,G}-\theta_{p,G})\).
The first index of each size key is \(c\). Use the upper
\(\beta\) endpoint when \(a_c\ge0\), the lower otherwise.
The ordinary terms in dimensions two through eight use the separate
volume and radial columns. The pooled price applies to every actual
label before averaging with the same tags throughout a flag. In
particular no product of independent copies of a shared tag is used.

The resulting upper side of (1) is nonnegative. The generator uses
the eight triples specified in its table and five radial choices.
No division by the ordinary LP mass occurs. The weighted incidence,
vertex and polygon terms remain in the inequalities even on the
boundary where the ordinary terms vanish.

## Control

The common [eight-dimensional control](compact_angular_flux_control.py)
reconstructs the walk incidences \(C_j^d\) at every even
\(j\le d\) for \(d=4,6,8\), including the whole chamber, and the
vertex copies, energies, wall products and quartet bounds at the same
incenter. It uses the ordinary face series for volumes through
dimension eight and outward turn intervals at all polygon corners.
The [radial check](compact_angular_flux_balance.md) uses direct
integral enclosures for polygons and minimizes the radial quadratic
on a certified interval in higher dimensions. It also records the
results for volume-matched mixtures separately. The control checks
one example. A dimension exclusion requires a separate proof.
