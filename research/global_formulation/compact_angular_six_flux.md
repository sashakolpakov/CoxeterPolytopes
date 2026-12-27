# Even face cancellation and the flux from six-faces

These [proposed rows](compact_angular_six_flux.py) apply to compact
hyperbolic Coxeter chambers in dimensions nine and ten, with the same
lift in the eight-dimensional control. They use the existing measurements
and leave all parent rows and feature prices intact. Independent review
is pending.

Use the one incenter vector \(z\), \(\delta=-z^2\), height \(H(x)=-z\cdot x\)
and projection weights \(W_F=-z_F^2\) from the
[four-face comparison](compact_angular_weighted_four.md). Suppress the
common scale and divisor \(\sum_p H(p)^2\). Write \(V_F,E_F,J_F\) for
the integrals on a \(d\)-face of \(1,\eta_F,\eta_F^2\), respectively,
with \(\eta_F=W_F/H^2\) and multiplier \(2/\omega_d\) for unit sphere
area \(\omega_d\). In particular \(V_p=1\). The ordinary columns sum
these integrals times \(\delta\) by dimension and retaining type.

## Cancellation in every even dimension

For \(G\subseteq F\) let \(I\) be the walls released in passing from
\(G\) to \(F\). Use the centered Gaussian on the retaining set of
\(G\) whose covariance is the inverse of its wall Gram. Write
\(\kappa(G,F)\) for the expectation of the product of its signs on
\(I\), including the empty product one. These expectations are
nonnegative by the [conditional sign expansion](compact_angular_higher_signs.md#lower-bounds-for-the-uniform-sphere).
The precision matrix is the original positive definite retaining Gram
with nonpositive off-diagonal entries.

The coefficient covariance in the basis of released normals projected
off the remaining walls is the corresponding principal block of that
same inverse, by Schur complementation. Thus every subset of \(I\)
has the same sign moment as in its own intermediate face. By simplicity,
these subsets index all faces between \(G\) and \(F\). For even
\(k=\dim G\) and \(m=\dim F\), expanding the orthant indicator and
using symmetry for the odd products gives the exterior angle
\[
 2^{m-k}\beta(G,F)=
 \sum_{\substack{G\subseteq R\subseteq F\\\dim R\ {\rm even}}}
        \kappa(G,R).
\]
Insert this in the [exterior angle formula](compact_angular_contraction.md)
\(1=\sum_{G\subseteq F,\ k\ {\rm even}}(-1)^{k/2}V_G\beta(G,F)\).
Multiplying by \(2^m\) and interchanging summations gives
\[
 2^m=\sum_{\substack{R\subseteq F\\\dim R\ {\rm even}}} A(R),
 \qquad A(R)=\sum_{\substack{G\subseteq R\\k\ {\rm even}}}
                (-1)^{k/2}2^k V_G\kappa(G,R).
\]
Let \(u_0=1\) and \(\sum_{j\ {\rm even}}\binom mj u_j=0\)
for every positive even \(m\), with \(0\le j\le m\).
Every nonempty face interval is Boolean, so the Möbius coefficients
on its even ranks are exactly \(u_j\). Equivalently, summing the
following formula over the intermediate even faces cancels every
term except \(2^m\) by this recurrence. We obtain
\[
           A(F)=\sum_{j\ {\rm even}} 2^j u_{m-j} f_j(F).            \tag{1}
\]
This identity uses only the original geometry and holds even for a
face whose own dihedral angles are not Coxeter angles.

## Six dimensions and a common height shift

Write \(a_T\) for the [component energy floor](compact_angular_contact_moments.md)
so that \(e_T=f_T^\top G_T^{-1} f_T\ge a_T\delta\), where
\(f_i=-z\cdot n_i>0\). For each face set \(m_F=1+\sum_T a_T\)
over all its retaining components, including isolated nodes.
We have \(W_F=\delta+\sum_T e_T\ge m_F\delta\).
Take \(h\) to be the minimum of \(m_F\) over the complete schema of
rank \(n-6\). For six-faces use \(Z_F=W_F-h\delta\ge0\).
Set
\[
 C_j=\sum_{\dim F=6} Z_F f_j(F),\qquad
 K_{k,6-k}=\sum_{\substack{G\subseteq F\\\dim G=k,\ \dim F=6}}
                      Z_F V_G\kappa(G,F).
\]
The \(W_F\) contribution to \(C_j\) is the
[weighted count](compact_angular_near_walls.md) from the walk expansion.
Subtract \(h\binom{n-j}{6-j}\delta f_j(P)\), as every \(j\)-face lies
in this many six-faces by simplicity. Since \(u_2,u_4,u_6=-1,5,-61\),
equation (1) gives
\[
 0=-61 C_0+20 C_2-16 C_4+64 C_6
      +64\sum_F Z_F V_F-K_{06}+4K_{24}-16K_{42}.                   \tag{2}
\]
Drop \(-K_{06}\) to get an upper bound on the right. The shift
retains the contribution from the lower bound \(h\delta\) on every
six-face weight through the other terms of (1).

## Two and four signs on subfaces

For an occurrence \(T\) let \(R_T,Q_T\) be the sums of the two-sign
and four-sign expectations on that component. Use the
[exact aggregate prices and sign intervals](compact_angular_quartet_charge.md).
For a multiset \(S\) of components, independence of orthogonal blocks
and symmetry in each block give
\[
 R(S)=\sum_T R_T,\qquad Q(S)=\sum_T Q_T+\sum_{\{T,U\}}R_T R_U.
\]
The last sum is over distinct unordered occurrences, including pairs
of equal types. A dihedral component of label \(m\) has \(R_T=1-2/m\)
and \(Q_T=0\). Keep label five exactly. For \(m\ge6\) use the
[independent tags](compact_angular_face_series.md#unbounded-labels-and-checks)
\(6,\infty\) with probabilities \(6/m,1-6/m\) and prices \(2/3,1\).
The true price is their mean. The sign sums are affine separately in
each such price. The geometry, including each \(e_T\), stays fixed
under this averaging. The energy floors pool all labels at least five.

On a four-face \(D\), releasing a pair \(I\) of retaining walls
produces a six-face \(F_I\). Pairs in different components have
zero sign product in expectation. In each component use the
[lower pair prices](compact_angular_pair_charge.md) \(\rho_I^-\),
using the exact tagged prices for rank two. Since \(m_{F_I}\ge h\),
\[
 K_{42}\ge\delta\sum_D V_D\,\ell_D,\qquad
 \ell_D=\sum_I\rho_I^-(m_{F_I}-h).                                 \tag{3}
\]
The floor is computed on the remaining components after deleting
both nodes, including every part of a split component. All formulas
with tagged coefficients on the right are understood in expectation.

For \(j=2,4\), use the following upper price for each irreducible \(T\)
with \(\kappa_I\) its product expectation on the chosen nodes.
\[
                \sum_{|I|=j}\kappa_I e_{T-I}\le\nu_j(T)e_T.         \tag{4}
\]
Take zero when the rank is at most \(j\). Otherwise the sign total
\(b\) is \(R_T\) or \(Q_T\), and \(b\) always works by orthogonal
projection and nonnegativity. To tighten it, let \(C^-\) bound
\(G_T^{-1}\) entrywise below and \(P_I^+\) bound the padded inverse
of the remaining principal Gram entrywise above. For each matrix
entry set
\[
 B_{ab}=\max\left\{\sum_I x_I(P_I^+)_{ab}\ \middle|\
     \kappa_I^-\le x_I\le\kappa_I^+,\quad \sum_I x_I=b\right\}.
\]
The true sign vector is feasible. Starting at the lower endpoints
and filling in descending order of the entry prices gives the maximum
by exchanging any allocation to a cheaper entry while a dearer one
has room. Round \(B\) up and \(C^-\) down on the grid \(10^{-10}\).
Since \(f_T\) is positive, \(f_T^\top B f_T\) still bounds the left
side of (4) above. A nonnegative \(\nu\) with
\(\nu C^--B\) positive definite proves (4) by comparison with
\(\nu f_T^\top C^- f_T\). The generator checks positive leading
pivots of \(C^-\), searches the grid \(10^{-7}\) by bisection and
uses only a value with all pivots strictly positive or the direct
bound \(b\). The full symmetric matrices have undoubled entries.

For a polygon \(G\) let \(S\) list its retaining components. Fix
an occurrence \(T\) and put \(S'=S-\{T\}\). A quartet can have
four, two or zero nodes of \(T\) for a nonzero sign product.
Using (4), the coefficient bounding the remaining energy from \(T\)
in the sum over quartets is
\[
 \alpha_{S,T}=\nu_4(T)+R(S')\nu_2(T)+Q(S').
\]
Take \(b_c=\max_{S,T}\alpha_{S,T}\) over all retaining types of
rank \(n-2\) with \(c\) components and all occurrences. For each
tagging the constant part of \(Z_{F_I}\) is \((1-h)\delta\),
so use the exact tagged \(Q(S)\) with that sign. We obtain
\[
 \begin{split}
 \sum_{|I|=4}\kappa_I Z_{F_I}
 &\le (1-h)Q(S)\delta+\sum_T\alpha_{S,T}e_T\\
 &\le b_c W_G+q_S\delta,\qquad
 q_S=(1-h)Q(S)-b_c-\sum_T(b_c-\alpha_{S,T})a_T.
 \end{split}                                                       \tag{5}
\]
Here \(F_I\) denotes the incident six-face for that quartet.
The first line holds after averaging the tags by the separate
affinity above. Equivalently one may use the tagged sign weights
on the left before averaging. Multiply by \(V_G\) and sum for the
upper bound on \(K_{24}\). The common slope \(b_c\) permits using
the existing polygon sector measurements.

## Transferring volume to four-faces

Choose one rule \(\mu_F=0,1,m_F\) on all six-faces. At a four-face
\(D\), let \(\mu_D\) be the minimum of \(m_D\) and the \(\mu_F\)
on all incident six-faces. These faces arise by every pair deletion.
Write \(B=\log H\). With \(f(u)=(1-u/6)/5\) the
[radial identities](compact_angular_divergence.md) give
\[
 \operatorname{div}_F(f(\eta_F)\nabla_F B)
     =1+(\eta_F-\eta_F^2)/10 .
\]
On a facet \(T\) of \(F\) the outward derivative \(a=\partial_\nu B\)
is positive and \(\operatorname{div}_T(a\nabla_T B)=a(3+2\eta_T)\).
Both \(f(\eta_F)\) and \((3+2\eta_T)^{-1}\) are nondecreasing in
the direction \(\nabla_T B\), since each restricted \(\eta\) is a
constant times \(H^{-2}\). Thus
\[
 \operatorname{div}_T\left(\frac{a f(\eta_F)}{3+2\eta_T}\nabla_T B\right)
       \ge a f(\eta_F).
\]
Integrate on \(F\) and then on each \(T\). At a ridge \(D\), put
\(y=\eta_D,\ t=W_F/W_D,\ s=\sin\alpha\) for the interior dihedral
angle \(\alpha\) in \(F\). The [two-plane calculation](compact_angular_weighted_four.md#one-upper-bound-from-all-incident-polygons)
gives a sum at most \(ys(1-t)\) for the two products of successive
outward derivatives. Also \(\eta_T\ge\eta_F=ty\) and
\(0\le W_F-\mu_F\delta\le t(W_D-\mu_D\delta)\).
Using \(\omega_6/\omega_4=2\pi/5\), each pair of flags contributes
at most \(s y(W_D-\mu_D\delta)\) times
\[
                t(1-t)\frac{1-ty/6}{3+2ty}.
\]
This factor is convex in \(y\) on \([0,1]\). At zero it is at
most \(1/12\), and at one it is at most \(3/50\). Indeed the
latter reduces to
\[
 p(t)=9/50-22t/25+7t^2/6-t^3/6\ge0.
\]
For \(t\le1/2\) replace the last two terms by \(13t^2/12\)
from below and use the negative discriminant. For \(t\ge1/2\),
\(p'(t)\ge-22/25+(7/3-1/2)t>0\).

Put \(r=n-4,\ N=\binom r2\) and \(c\) the number of components
retaining \(D\). As in the [four-face flux](compact_angular_radial_four.md),
the sum of sines is at most
\(A=N-(r-c)(1-\sqrt3/2)\), using the \(r-c\) direct bonds.
Round \(A\) upwards. The chord between the endpoint bounds gives
\(B_c=A/12,\ D_c=B_c-3A/50\). If \(c=r\), then \(1-t=x_i^2+x_j^2\)
for the two orthogonal dual coordinates with \(\sum_i x_i^2\le1\).
The mean is at most \(u=2/r\le1/2\). By concavity the summed bound
at zero improves to \(B_c=Nu(1-u)/3\). Keep the endpoint \(3N/50\)
at one, taking \(D_c=B_c-3N/50\). In all cases \(B_c\ge2D_c>0\).
Summing and using \(E_F-J_F\ge0\) gives
\[
 2\pi\sum_F\left[W_F V_F+
        \delta\left((m_F-\mu_F)(E_F-J_F)/10-\mu_F V_F\right)\right]
 \le\sum_D(W_D-\mu_D\delta)(B_c E_D-D_c J_D).                       \tag{6}
\]

## The final linear comparison

Write \(B_*=\max_c B_c,\ L_D=B_c E_D-D_c J_D\). Since
\(0\le L_D\le B_* V_D\), the right side of (6) is at most
\[
 B_*\widetilde V_4+\delta\sum_D
        \big[(m_D-\mu_D)L_D-m_D B_* V_D\big],\qquad
 \widetilde V_4=\sum_D W_D V_D.
\]
Independently choose \(\lambda_D=0,1,m_D\) on four-faces by one rule
and let \(\lambda_G\) be the minimum of \(m_G\) and all incident
\(\lambda_D\). Use the [four-face flux inequality](compact_angular_radial_four.md#the-resulting-rows)
with its nonnegative four-face demand in \(E_D-J_D\) dropped. For
its polygon coefficients \(\widehat B_c,\widehat D_c=\widehat B_c/2\)
write \(L_G=\widehat B_c E_G-\widehat D_c J_G\). Here \(c\) counts
the components retaining \(G\). Then
\[
 \widetilde V_4\le\delta\sum_D\lambda_D V_D+
          \frac1{2\pi}\sum_G(W_G-\lambda_G\delta)L_G .
\]
Take upward rational bounds \(P\ge32/\pi,\ U\ge1/(2\pi)\) and
put \(A_*=P B_*,\ P_*=A_*U\). Both roundings multiply nonnegative
flux sums before any splitting. The resulting upper bound for the
term \(64\sum_F Z_FV_F\) of (2) is
\[
 \begin{split}
 &\delta\sum_F\left[64(\mu_F-h)V_F-
                        \tfrac{32}5(m_F-\mu_F)(E_F-J_F)\right]\\
 &+\delta\sum_D\left[A_*(\lambda_D-m_D)V_D+
                             P(m_D-\mu_D)L_D\right]
       +P_*\sum_G(W_G-\lambda_G\delta)L_G .                         \tag{7}
 \end{split}
\]
Insert (3), (5) and (7) into (2). The resulting expression is
nonnegative. All summands use ordinary columns and weighted counts
except \(W_G(P_*L_G+4b_c V_G)\). For this last expression use the
[sector tangent](compact_angular_weighted_four.md#reading-the-polygon-integrals-from-turns)
at reciprocal radius parameter \(y\). The coefficients on \(W_G\beta\)
and \(W_G\theta\), respectively, are
\[
 P_*(\widehat B_c y^2-\widehat D_c y^4)+4b_c,\qquad
 P_*\left[\widehat B_c(1-2y)-\widehat D_c(1-4y^3)/3\right]-4b_c.
\]
The first is positive, so take the upper exterior angle in every
size key. This gives the stated rows for all three choices at each
transfer and the five original sets of sector tangents.

For control with only ordinary volumes fixed, the least contribution
of the six-face radial correction is obtained at \(\eta_F=1/2\).
The four-face reward is nonnegative and can be set to zero for a
lower bound. The polygon debit uses the maximum of
\(\widehat B_c\eta_G-\widehat D_c\eta_G^2\) at \(\eta_G=1\).
These choices check adverse bounds in a relaxation. The geometric
lift itself uses the actual integrals throughout.
