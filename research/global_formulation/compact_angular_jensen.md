# Polygon turns with the ordinary and squared height measures

The [generator](compact_angular_jensen.py) uses the existing coordinates
of the [edge interval model](compact_angular_speed_bins.md). For every
compact hyperbolic Coxeter chamber in dimension nine or ten, keep the
parent lift, including all 26 free feature prices, and use the same
[incenter](compact_inradius_moments.md). Dimension eight uses the same
construction for the control. All observations are simultaneous on the
original chamber. No face is assumed Coxeter and no bound on the number
of facets, the length of an edge or a dihedral label is used.

## Two sums of the same turns

Take a future timelike representative \(z\) of the incenter. At a unit
vertex \(p\) write \(H=-\langle z,p\rangle\), \(\delta=-z^2\) and
\(\lambda=\delta/H^2\). Suppress the common multiplier in every sum,
including the divisor \(M=\sum_p H^2\). Then the parent total, slack
and inverse-height moment are \(M\), \(\sigma=\sum_p\delta\)
and \(\theta=\sum_p\delta\lambda\).

On a polygon \(P\), let \(W=-z_P^2\) for the projection to its Lorentz
span. Project the chamber to the Klein chart \(-\langle z,y\rangle=1\).
At a corner of \(P\) let \(\Delta\) be the exterior angle of this
Euclidean polygon, measured in **turns**. Each polygon contributes one
full turn, so weighting each of its corners by \(W\) gives a sum of \(W\).
Thus with the [walk weights](compact_angular_weighted.md) we have
\[
 \sum_{p,P}\delta\Delta=\delta f_2,\qquad
 \sum_{p,P}W\Delta=\sum_P W=\sum_{m=2}^n S_{m,2}=B,\qquad
 \sum_{p,P}W=\sum_{m=2}^n\binom m2 V_m=C_* .
\]
Here \(V_m\) counts vertices of supporting \(m\)-faces with their walk
weights, and \(S_{m,2}\) counts polygons in those faces. The empty
support gives \(V_n=\sigma\) and \(S_{n,2}=\delta f_2\).
Every unordered pair of directions at a vertex gives one polygon.

Let \(i,j\) be this pair, let \(k\) be the intrinsic cosine of the
corner, \(s=\sqrt{1-k^2}\), and \(x,y\) the two inward derivatives of
\(-\log H\). We have \(0\le k<1\) by inverse positivity and simplicity.
As in the [projected corner formula](compact_angular_cross_turns.md#a-direct-area-bound-from-the-projected-corner),
\[
 u=\frac W{H^2}=1-\frac{x^2+y^2-2kxy}{s^2},\qquad
 \cot(\pi-2\pi\Delta)=\frac{k-xy}{s\sqrt u}.
\]
Indeed the image of an inward unit direction \(v\) with derivative
\(x\) has tangent \((v+xp)/H\). Its squared norm is \((1-x^2)/H^2\),
and the determinant on the two image tangents is \(s^2u/H^4>0\).
Since \(xy\le (1+k)(1-u)/2\) by \((x-y)^2\ge0\), the half-angle
formula gives
\[
 \Delta\ \ge\ F_k(u)=\frac1\pi
    \arctan\sqrt{u\,\frac{1+k}{1-k}} .
\]
Equality holds when \(x=y\). We also use \(G_k(u)=\sqrt{uF_k(u)}\).
Both functions vanish at zero, increase in \(k,u\), and are concave in
\(u\) on \([0,1]\). For \(F_k\) this follows by composition of increasing
concave functions. For \(G_k\) use the increasing concave geometric mean.

## Splitting the retained fraction before Jensen's inequality

We want a lower form for \(\sum_{p,P}\delta\Phi_k(u)\), where \(\Phi\)
is either \(F\) or \(G\). At a vertex let \(T\) denote a component
occurrence, \(C_T\) its inverse unit wall Gram and \(f_a=-\langle
z,n_a\rangle\) the height of an outward unit wall normal. Write
\(\xi_T=f^\top C_T f/H^2\). Orthogonality gives
\(1=\lambda+\sum_T \xi_T\). The [incenter floor](compact_inradius_moments.md#using-one-centre-in-the-moment-system)
gives \(f_af_b/H^2\ge\rho\lambda\), \(\rho=1/232\).

For a corner call its one or two components meeting \(\{i,j\}\)
the touched occurrences. In a touched \(T\) let \(J\) be the
released nodes and \(C_{T,J}\) the inverse on the remaining nodes,
padded with zeros. Thus \(C_{T,\varnothing}=C_T\). By the nonnegative
[walk expansion](compact_angular_walks.md), \(0\le C_{T,J}\le C_T\)
entrywise. Put \(h_{T,J}=\mathbf1^\top C_{T,J}\mathbf1\). Define
\[
 o=n-\sum_{T\ {\rm touched}} |T|,\qquad h=1+\rho o,\qquad
 D=h+\rho\sum_{T\ {\rm touched}} h_{T,\varnothing},\qquad
 D'=h+\rho\sum_{T\ {\rm touched}} h_{T,J}.
\]
The following table splits the unit mass at this corner and describes
how much is retained in \(u\). Inside each touched component the last
row runs over **ordered** entries. All sums over touched components
use the actual occurrences.

| Part | Mass | Fraction retained |
|---|---:|---:|
| Outside excess | \(1-\sum_{T\ {\rm touched}}\xi_T-h\lambda\) | \(1\) |
| Incenter floor | \(\lambda D\) | \(D'/D\) |
| Entry \(a,b\) of \(T\) | \(C_{T,ab}(f_af_b/H^2-\rho\lambda)\) | \(C_{T,J,ab}/C_{T,ab}\) |

The outside mass is nonnegative since every remaining inverse has
diagonal entries at least one. The last denominators are positive
by connectedness. The masses sum to one. Their retained parts sum
to \(u\) by projecting off the walls retaining the polygon, which
replaces \(C_T\) by \(C_{T,J}\) precisely in the touched components.
Consequently Jensen's inequality gives a lower bound on \(\Phi_k(u)\)
by multiplying each mass by the value of \(\Phi_k\) at its fraction.

This calculation uses the perspective
\[
       P_k(A,B)=A\Phi_k(B/A)\qquad(0\le B\le A,\ A>0).
\]
It increases weakly in each argument by concavity at zero and
monotonicity. Lower enclosures of both arguments therefore suffice.
For the first two parts the resulting expression, before rounding,
is
\[
   p\left(1-\sum_{T\ {\rm touched}}\xi_T\right)
       + b\lambda,\qquad
   p=\Phi_k(1),\quad b=P_k(D,D')-h p .
\]
Use the very same lower price \(p\) in both places. Its total multiplier
is exactly the nonnegative outside excess.

### Unbounded dihedral labels

An occurrence \(T=I_2(m)\) in the pool has \(m\ge5\) and
\(h_{T,\varnothing}=2/(1-\cos(\pi/m))>10\). Use 10 as a lower
bound in \(D\). With both nodes released use \(h_{T,J}=0\),
no excess term and the lower cosine \(\cos(\pi/5)\). With one
released node use \(h_{T,J}=1\) and \(k=0\), since the other
released direction belongs to a different component.

In this last case the only nonzero retained entry is the diagonal
of the remaining node. Its retained fraction is
\(\sin^2(\pi/m)\le9/25=d\), since \(\cos(\pi/5)>4/5\).
Concavity bounds the contribution of this entry from below by
\[
 \frac{\Phi_0(d)}d\left(\xi_T-x_i^2-\rho\lambda\right)
\]
where \(i\) is the released axis with slope \(x_i\). Indeed the
parenthesis is the remaining squared wall height divided by \(H^2\)
above the incenter floor, by the one-axis projection identity.
No upper bound on \(C_T\) enters. The full pool is used in both
orders of the pair measurements.

## Summation on the existing coordinates

Use the [ordinary matrices](compact_angular_transport_moments.md),
[ordered occurrence pairs](compact_angular_transport_pairs.md)
and [incenter pair moments](compact_inradius_moments.md#a-common-moment-matrix-for-two-marked-components).
For an internal pair \(i,j\) in a component of type \(T\), the
first two parts sum to
\[
          p(m_T-E_T)+b\theta_T
\]
where \(m_T,E_T,\theta_T\) are the sums of \(\delta\),
\(\delta\xi_T\), \(\delta\lambda\) on its occurrences.
Each entry of a finite type outside the pool contributes
\[
  P_k(C_{T,ab},C_{T,J,ab})\,(Q_{T,ab}-\rho\theta_T),
  \qquad Q_{T,ab}=\sum_{p,T}\delta f_a f_b/H^2.
\]
Store both off-diagonal orders on one column.

For one node from \(T\) and one from \(U\), the first two parts
give, per choice of the two nodes,
\[
 \frac{p(P_{TU}-R_{TU}-R_{UT})+b Z_{TU}}{1+\mathbf1_{T=U}} .
\]
Here \(P_{TU},R_{TU},Z_{TU}\) sum \(\delta,\delta\xi_T,\delta\lambda\)
on ordered distinct occurrences. Use one ordering of the types.
For equal types the factor two corrects the ordered diagonal.
The pooled count sums over the tags of both occurrences, with
all three tags \(5,6,\infty\) allowed independently.
In particular, different tags in the same pool contribute twice
to its ordered diagonal.

Each single-axis excess is independent of the other occurrence.
Sum it \(n-|T|\) times for each choice of the node in \(T\).
For a pooled axis use the sum of all its ordinary edge classes for
\(Y_{Ti}=\sum_{p,T}\delta x_i^2\), giving the coefficient
\(\Phi_0(d)/d\) on \(E_T-Y_{Ti}-\rho\theta_T\). This uses the
same occurrence and directed-edge identifications as the parent.
All calculations hold before averaging over labellings or tags.

Call the resulting internal and cross sums \(I_\Phi,A_\Phi\).
The ordinary comparison is
\[
                    \delta f_2\ge I_F+A_F .
\]
For the weighted comparison take \(t\ge0\). At one corner
\[
 W\Delta\ge H^2G_k(u)^2\ge 2t\delta G_k(u)-t^2\delta\lambda .
\]
Put \(N=\binom n2\) and \(\Theta_I=\sum_T\binom{|T|}2\theta_T\).
Use price \(v\) on internal corners and \(t\) on all others to obtain
\[
        B\ge 2v I_G+2t A_G-v^2\Theta_I-t^2(N\theta-\Theta_I).
\]
Take \(t=1/2,2/3,1,3/2,2,4,8,16\) and \(v/t=1/2,1,2\).

## Comparing the two means of the retained fraction

Here a second inequality directly uses total height. We have
\(4\Delta\ge4F_0(u)\ge\sqrt u\) by concavity of \(\arctan\)
between zero and one. For \(0<r\le1\) put \(a_r=(1+r/2)/(1+r)^2\).
Then
\[
 u^{3/2}-\tfrac12(3ru-r^3)
    =(\sqrt u-r)^2(\sqrt u+r/2)\ge a_r(u-r^2)^2
\]
since \((z+r/2)/(z+r)^2\) decreases on \([0,1]\).
Multiply by \(H^2\). Bound the last square using
\(H^2(u-r^2)^2\ge2t\delta(u-r^2)-t^2\delta\lambda\)
for any signed \(t\). This gives
\[
 4B\ge\tfrac32 r C_*-\tfrac12 r^3 NM+
      a_r\big[2t(U-r^2N\sigma)-t^2 N\theta\big],
   \qquad U=\sum_{p,P}\delta u .
\]
In \(U\), start with \(N\sigma\). For each internal pair subtract
\(E_T\) and add \(\operatorname{tr}(C_{T,J}Q_T)\), zero for the pool.
For each axis subtract \((n-|T|)Y_{Ti}\), since two components
lose exactly the two squared projections. This counts every corner
once. Take \(r=1/2,3/4,1\) and \(t=\pm1/2,\pm1,\pm2\), omitting
positive \(t\) when \(r=1\).

## Rounding, comparison and control

Use the [rational enclosures](compact_angular_dual.md) for inverse
entries, cosines and arctangents. Round the cosine and square root
in \(F\) down, divide by the upper enclosure of \(\pi\), and use
the exact \(F_0(1)=1/4\). Round the square root in \(G\) down as
well. Round the resulting prices, perspectives and pooled slope
down to multiples of \(10^{-9}\) at the indicated nonnegative
multipliers. Use lower inverse entries in both arguments of the
perspectives. In \(U\) alone use upper inverse entries when \(t<0\)
and lower entries otherwise. All other operations use exact rationals.

At the level of the geometric estimates, replacing each \(\Phi\)
by its chord from zero to one in the ordinary comparison gives
\(\Delta\ge F_k(1)u\), the linear two-direction
[cap estimate](compact_angular_transport_moments.md#polar-maxima-with-the-same-moments)
with exact pair angles. Retained fractions strictly between zero
and one yield a gain before rounding. The [planar charges](compact_angular_planar.md)
and [projected area comparison](compact_angular_cross_turns.md) bound
the angle increase from below. Here the ordinary comparison bounds
that increase from above. The weighted comparisons use the
[walk totals](compact_angular_weighted.md) together with ordinary
moments at the same centre. None of these comparisons implies a
positive uniform lower bound on normalized ordinary mass by itself.
No strict improvement of the optimum or dimension exclusion is claimed.

The exact control uses the actual incenter of the stored chamber
and tests all the original walls. It divides products of the
stored root heights by two for unit normals. It reconstructs each
polygon's squared height from its retaining Gram and computes the
support weights by inversion on the face poset. It checks the
weighted polygon sum, both bounds on \(U\) against the direct ratios,
and every generated row in the root field. This uses the exact
full turn of each projected polygon without numerical integration.
