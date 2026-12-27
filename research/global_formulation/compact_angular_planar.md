# Polygon area from the ordinary wall moments

Use the [even face energies and ridge fluxes](compact_angular_divergence.md)
together with the [ordinary moment matrices](compact_angular_transport_moments.md),
[ordered component energies](compact_angular_transport_pairs.md) and
[face series](compact_angular_face_series.md). All are measurements of
one compact hyperbolic Coxeter chamber with the same interior timelike
vector \(z\). Keep dimensions nine and ten, and the dimension-eight
control. There are no additional columns, label restrictions or choices
of centre. Every parent row and all 26 free feature prices remain.
The [new rows](compact_angular_planar.py) compare the energy used at
vertices with the area of the polygons of each retaining type.

## The boundary of a polygon

Use the notation of the [divergence calculation](compact_angular_divergence.md#a-common-height-on-all-faces).
In particular \(H=-\langle z,p\rangle\), \(B=\log H\),
\(\eta_F=-\langle z_F,z_F\rangle/H^2\) for the projection \(z_F\)
to the Lorentz span of a face \(F\). For an edge \(e\) of a polygon
\(F\) put \(a=\partial_\nu B\), where \(\nu\) points out of \(F\)
across \(e\). The projection of a wall normal off the walls retaining
\(F\) adds nonnegative multiples of those normals. Thus \(a>0\)
by the original wall inequalities. As \(0<\eta_e\le1\),
\[
 \operatorname{div}_e(a\nabla_e B)=a(-1+2\eta_e)\le a,
 \qquad \Delta_F B=1+\eta_F.
\]
Integrate the first identity on each segment and sum. At a vertex
let \(i,j\) be the two axes released for \(F\), \(u_i,u_j\) the
inward unit duals, \(x_i=-dB(u_i)>0\),
\(k=\langle u_i,u_j\rangle\ge0\) and \(s=\sqrt{1-k^2}\).
The [two endpoint contributions](compact_angular_divergence.md#the-two-contributions-at-a-ridge)
add to
\[
 L_{ij}=a x_j+b x_i=
 \frac{2x_i x_j-k(x_i^2+x_j^2)}s\ge0,\qquad
 a=(x_i-kx_j)/s,\quad b=(x_j-kx_i)/s .
\]
The outward conormals at the two edge endpoints under consideration
are \(-u_j,-u_i\), which gives the displayed positive signs.
The divergence theorem on the polygon now gives
\[
 \sum_{p\in F} L_{ij}
   \le\int_{\partial F}a
   =\operatorname{area}(F)+\int_F\eta_F
   \le 2\operatorname{area}(F).                              \tag{1}
\]
Here the sum is over vertices. No polygon is assumed Coxeter.

Let \(\gamma=\delta/\sum_p H(p)^2\), \(\delta=-\langle z,z\rangle\),
including any overall scaling of the observations. For each polygon
retaining type \(S\) use the budget
\[
             B_S=2\pi\big(V_2(S)+E_2(S)\big).
\]
This is \(\gamma\) times the middle expression in (1) summed on
that type, since \(2/\omega_2=1/(2\pi)\). Sum budgets over the
tags \(5,6,\infty\) of the same dihedral pool. Throughout this note
the type of a retaining diagram records the multiset of its
nonsingletons after this pooling. The rank supplies the singleton
count. The moments of the vertices use exactly the same pooling.

## A quadratic charge and its minimum per unit energy

Drop pairs in different components in (1), by nonnegativity.
For an occurrence of a component \(T\) outside the dihedral pool
write \(C\) for the inverse unit wall Gram, \(f_h=-\langle z,n_h\rangle\)
for the unit wall heights, and \(v_{ih}=C_{ih}/\sqrt{C_{ii}}\).
Then
\[
 x_i=v_i f/H,\qquad k=C_{ij}/\sqrt{C_{ii}C_{jj}},\qquad
 L_{ij}= f^\top P_{ij}f/H^2,
\]
where
\[
 (P_{ij})_{ab}=
 \frac{v_{ia}v_{jb}+v_{ja}v_{ib}-
          k(v_{ia}v_{ib}+v_{ja}v_{jb})}{s}.
\]
Every entry is nonnegative. Indeed \(v_{ia}\ge k v_{ja}\)
by nonnegativity of \(C_{ia}-C_{ij}C_{ja}/C_{jj}\). This
difference is the corresponding entry of the principal inverse
after deleting \(j\), padded with zeros. Interchange \(i,j\)
to obtain the other comparison.

Use the [rational enclosures](compact_angular_dual.md) of \(v,k\).
Take lower endpoints in the positive terms of the numerator,
upper endpoints in the subtracted terms, and increase the result
to zero if negative. Divide by an upper bound on \(s\) and round
down. Let \(P_D^-\) be the sum of these lower matrices over
all pairs in \(T\) with residual type \(D\) on deleting \(i,j\).
For each such group use the linear form and constant
\[
   F_{TD}=\operatorname{tr}(P_D^- Q_T),\qquad
   \lambda_{TD}\le\min_{a,b}\frac{(P_D^-)_{ab}}{C^+_{ab}},
   \qquad Q_T=\gamma\sum_{p,T}ff^\top/H^2 .
\]
Here \(C^+\) denotes the entrywise upper bound from the parent
trace calculation, positive by connectedness. Store both orders
of the off-diagonal in both coefficient arrays before division.
For each occurrence the lower quadratic charge is at least
\(\lambda_{TD}e/H^2\) where \(e=f^\top C f\). All entries of
\(ff^\top\) are nonnegative. This comparison retains a fraction
of the charge when only the energy on a subpopulation is known.

## Conditioning on the retaining components

For the fixed occurrence of \(T\) let \(r=n-|T|\) and let \(A\)
be the multiset of nonsingletons **outside** that occurrence.
The resulting polygon has type \(D+A\), adding multisets.
Write \(E_T\) for the sum of \(\gamma e/H^2\) and \(R_{TX}\)
for that sum with multiplicity \(m_X(A)\) of a nonsingleton \(X\).
Only distinct occurrences form these ordered pairs.

Use two families of rows. In both, add the demands over every
\(T,D\) before comparing with the budget.

* For a fixed target type use \(B_S\). If \(r\le1\), charge
  \(F_{TD}\) to \(S=D\). For \(r=2,3\) there is at most one
  outside nonsingleton, so charge
  \(\lambda_{TD}(E_T-\sum_X R_{TX})\) to \(S=D\).
  At every rank, for \(|X|\ge r-1\) charge
  \(\lambda_{TD} R_{TX}\) to \(S=D+\{X\}\).
  Indeed the remaining rank is at most one if \(X\) occurs,
  and an outside nonsingleton then occurs exactly once.
  Other cases may be dropped.
* For any nonsingleton multiset \(U\), including the empty one,
  let \(b_U(S)=\prod_X\binom{m_X(S)}{m_X(U)}\). Use
  \(\sum_S b_U(S)B_S\). Choosing the marks all inside \(D\),
  or with exactly one outside, gives
  \[
     b_U(D+A)\ge b_U(D)+
       \sum_{X\in\operatorname{supp} U} b_{U-\{X\}}(D)m_X(A).
  \]
  Hence use
  \(b_U(D)F_{TD}+
     \lambda_{TD}\sum_X b_{U-\{X\}}(D)R_{TX}\),
  with the same sum over distinct types in the support.
  Repeated occurrences have the usual subset multiplicities.
  For \(U\) empty this row uses every internal quadratic charge
  at every rank.

In particular no independent distribution of the exterior
components has been assumed. A singleton \(T\) has no internal
pair and still contributes to the full retaining diagrams.

## Unbounded labels

For \(T=I_2(m)\) with \(m\ge5\) there is a single pair and
\(D\) is empty. The two axes span the component. Thus
\[
 e/H^2=(a^2+b^2+2kab)/s^2,\qquad
 L_{ij}=s\big(k e/H^2+2ab\big)\ge sk e/H^2.
\]
For \(m\ge6\), concavity of sine between zero and \(\pi/3\)
gives \(sk=\sin(2\pi/m)/2\ge(6/m)\sqrt3/4\).
For \(m=5\) use \(sk\ge\sqrt3/4\).
In the [ordinary tag split](compact_angular_face_series.md#unbounded-labels-and-checks)
this multiplier of \(\sqrt3/4\) is the probability of avoiding
the tag \(\infty\). Since \(e/H^2\le1\), subtracting the whole
ordinary count with tag \(\infty\) covers the lost energy.

Write \(I\) for the pool. Use the following lower charges in
place of \(F_{TD}\) and \(\lambda_{TD}R_{TX}\), respectively,
where \(0<\kappa\le\sqrt3/4\) is rational.
\[
 \kappa(E_I-M_{n,\infty}),\qquad
 \kappa\left(R_{IX}-\sum_{Y:\operatorname{pool}(Y)=X}
                                     P_{n,\infty,Y}\right).
\]
The second formula counts the other occurrence with its full
multiplicity. Only the **first** tag is fixed to infinity.
If \(X=I\), the terms for \(Y=5,6\) each use the shared pair
column once, and \(Y=\infty\) uses its ordered diagonal once.
Pooling on the second occurrence is independent of the first
tag, even when both actual labels agree. Negative lower charges
are valid by nonnegativity. Retain the rows without these
charges as well. The pool always leaves at least six outside
nodes, so its singleton-only case at \(r=2,3\) never arises.

The generator rounds \(\pi\) upward in the budgets, uses all
degrees through rank \(n-2\) for the marks and suppresses empty
demands and identical rows. The bounds hold before any averaging
of the vertex labellings.

## Dimension-eight control

Use the two interior centres of the ordinary transport test,
setting the common factor \(\gamma=1\) throughout. Compute
\(Q_T,E_T,R_{TX}\) directly in the quadratic field. The stored
wall normals have squared length two, so their wall products are
divided by two for the unit normalization. For each actual
internal corner check the lower charge against \(L_{ij}\)
by squaring after checking both signs. Determine the target
by deleting the two actual walls and accumulate the charges
with their exact marking multiplicities. Check each generated
demand against those sums. A separate coefficient check covers
the pooled second mark and the ordered repeated infinity tag.

Compute \(V_2\) by the signed volume table and compare to direct
products of the angle tables on the actual faces. Use exactly
the [auxiliary energy ceiling](compact_angular_divergence.md#a-volume-bound-for-the-energy)
from the divergence control, taking the minimum over its radii.
This ceiling is at least the actual \(E_2\), so it may replace
that energy on the upper side of (1) for the regression.
The check compares the direct lower charges with this auxiliary
budget using a lower enclosure of \(\pi\), then checks every
generated row. It does not compute the true centre-dependent
integral by quadrature. These are proposed constraints, with
no change to the reviewed dimension bounds.
