# Singleton times at two ends of one diameter

Let \(p,q\) realize the selected diameter \(\Delta\), with
\(r=\operatorname{sech}\Delta\le1/11\). Suppose both links are
\(E_8+A_1\). Write \(L,K\) for the lengths of their respective
singleton edges, \(s=\tanh L\), \(t=\tanh K\). If \(n,v\) are
the outward old and opposite singleton normals at \(p\), purity
gives \(v=\sinh L\,p-\cosh L\,n\). Similarly
\(u=\sinh K\,q-\cosh K\,m\) at \(q\).
[Pure opposite and edge units](compact_e8_opening_rows.md)

When the two pairs of walls are disjoint,
\[
 \sinh L\sinh K\cosh\Delta
 =-(\cosh L\,n+v)\cdot(\cosh K\,m+u).
\]
All four expanded terms are nonnegative. At least one is positive
because the left side is positive. A positive distinct Coxeter wall
contact is at least one half, and each coefficient is at least one.
Thus \(\sinh L\sinh K\ge r/2\).

If one wall is common, orient each singleton edge from its base on
the common wall \(a\), changing its orientation when necessary.
The remaining two wall normals have the form
\(b=\sinh L\,p_0-\cosh L\,a\),
\(c=\sinh K\,q_0-\cosh K\,a\). The bases lie in \(a^\perp\).
Acuteness of the two distinct walls gives
\(st\cosh d(p_0,q_0)\ge1\), hence \(st\ge r\) because the bases
are chamber vertices. If both walls were common, uniqueness of
their common perpendicular would identify the two segments.
The distinct diameter endpoints would then be its ends, impossible
since \(\tanh(L/2)\le21/50\) and \(\cosh\Delta\ge11\).
[Wall-height cap](compact_surviving_openings.md) ·
[Diameter floor and common measure](compact_diameter_pair.md)

It follows in every case that
\(4s^2t^2\ge r^2(1-s^2)(1-t^2)\). Set \(U=s^2+t^2\).
Since \(4s^2t^2\le U^2\),
\[
 (4-r^2)U^2+4r^2 U-4r^2\ge0,\qquad U\ge\frac{2r}{2+r}.
\]
The last bound follows from the positive root. It is sharp for the
preceding scalar product condition when the two speeds agree.
Each \(E_8,E_8\) diameter pair therefore contributes a mean squared
singleton speed of at least \(r/(2+r)\), which is at least
\((121/23)r^2\) for \(r\le1/11\). At the largest possible radius
parameter \(r=1/11\) the mean square is at least \(1/23\), including
on the face where the half-edge and axial means coincide.

In the scalar flow coordinates let \(M=N_{A_1}\), \(S=\int s^2\)
on the uniformly chosen endpoint of type \(E_8+A_1\), and
\(D=1-\sum E_T\). A mixed pair has \(M=1/2\), and the exact
Jung radius bound gives \(121D\le1\) pointwise. A \(D_9,D_9\)
pair has \(M=0\). Consequently every diameter pair obeys
\[
                 23S+2(1-M)\ge121D .
\]
The type-specific deficits
\(D_E=N_{A_1}-E_{A_1}-E_{E_8}\) and
\(D_D=N_{D_9}-E_{D_9}\) are the respective endpoint integrals of
the same \(r^2\). On a mixed pair \(D_E=D_D=r^2/2\), so
\(23S\ge121(D_E-D_D)\). Also \(121D_E\le M\) and
\(121D_D\le N_{D_9}\). [Exact component traces](compact_nine_traces.md)

The [three-tip speed bound](compact_endpoint_scalar_gram_lp.md)
gives \(s\ge s_0=41/1000\). On an \(E_8,E_8\) pair one can
use the larger of \(s_0^2\) and \(r/(2+r)\). As a function of
\(u=r^2\), the latter is concave because its derivative is
\(1/[\sqrt u(2+\sqrt u)^2]\), decreasing for \(u>0\).
Let \(r_0=2s_0^2/(1-s_0^2)\). The secant \(b+ku\)
through \((r_0^2,s_0^2)\) and \((1/121,1/23)\) lies below this
larger bound on the full interval. It gives
\(S\ge bM+k(D_E-D_D)\). On a mixed pair also \(S\ge s_0^2/2\),
which yields the further row
\(S\ge bM+kD_E-[k/121-(s_0^2-b)]N_{D_9}\).
All rows use existing scalar variables. The local control uses
oriented edges of the compact regular right-angled hyperbolic
hexagon, including one shared endwall and four distinct endwalls.

## Choosing the two feet on the positive cross contact

In the distinct-wall case choose a positive cross contact and
reorient each segment from its foot on that particular facet.
The distances between any two chosen feet are bounded by the
same chamber diameter. In the transport identity the positive cross
contact now carries both factors \(\cosh L\) and \(\cosh K\).
Its contribution is at least \(\cosh L\cosh K/2\), with all other
terms nonnegative. Consequently \(st\ge r/2\) on the distinct case.
The shared-wall proof above gives \(st\ge r\). On every
\(E_8,E_8\) pair,
\[
             (s^2+t^2)/2\ge st\ge r/2\ge(11/2)r^2 .
\]
At \(r=1/11\) the improved mean-square floor is \(1/22\).
The global type corrections now yield
\(22S+2(1-M)\ge121D\) and \(2S\ge11(D_E-D_D)\).
The previous secant argument applies with \(r/2\), switching at
\(2s_0^2\), and retains the positive geometric speed floor on mixed
pairs.

Write \(y=w^2/(1+w^2)\) for the singleton half-time observable.
Since \(s^2=4y(1-y)\), concavity of this quadratic gives
\(4\bar y(1-\bar y)\ge r/2\) on an \(E_8,E_8\) pair. Thus
\(\bar y\ge[1-\sqrt{1-r/2}]/2\). The right side as a function
of \(u=r^2\) is concave on the required range: its derivative is
proportional to \(1/[r\sqrt{1-r/2}]\), decreasing there. Its
secant through zero gives \(\bar y\ge(139/100)r^2\), as verified
by the single rational comparison at \(r=1/11\). On the mixed
pair the singleton half has \(y\ge s_0^2/4\). This gives two further
linear rows involving the same type-specific deficits.

## The mixed pair and the first dotted wall at D9

At a \(D_9\) end the first old wall \(n\) and its pure first opposite
\(W\) are ultraparallel, with \(-n\cdot W=1/y_1\). If
\(\sigma=\tanh d(n,W)\), the old opening formula gives
\(\sigma^2=1-y_1^2=2t_1^2-1\le15/64\). Here \(t_1\) is the speed
along the first actual *edge*, distinct from \(\sigma\). Its pure
opposite gives \(h=-p\cdot W=\sinh L_1\), so
\(h^2=(1+\sigma^2)/(1-\sigma^2)\).
Let \(z\) be the common-perpendicular foot on the old wall.
It belongs to the chamber and
\(h=\sinh d(n,W)\cosh d(p,z)\le\sinh d(n,W)/r\).
Hence \(\sigma^2\ge r^2/(1-r^2)>r^2\) at every such endpoint.
[First opening units](compact_d9_opening_rows.md) ·
[Containment and the two-pair foot comparison](compact_two_dotted_pairs.md)

In a mixed pair compare this unordered dotted pair with the physical
\(E_8\) singleton pair, whose speed is \(s\).
If the pairs coincide then \(s=\sigma>r\). Otherwise their feet give
\(s\sigma\ge r/2\), and \(s^2\ge16r^2/15>r^2\).
Thus the singleton itself satisfies \(s^2\ge r^2\) in the mixed case,
without knowing the wall identification. The three cell cases
give \(S\ge D_E\), \(2S\ge11D_E-9D_D\), and
\(Y\ge(139/100)D_E-(139/100-1/4)D_D\).
Adding the two type squares also gives
\(S+2\,\mathrm{TT}_{D_9,0}-N_{D_9}\ge D\).
In a mixed pair \(w=s/(1+\sqrt{1-s^2})\ge r/2\ge(11/2)r^2\).
This strengthens the mixed-cell correction in each of the two
[first-moment comparisons](compact_e8_singleton_pair.md), since the
axial height is at least the measured half-time.

## Identifying the same unordered pair across the diameter

At a \(D_9\) end the seven old nodes numbered 2 through 8 in flow
order form \(D_7\) and are perpendicular to both first dotted walls.
They vanish at each common-perpendicular foot, which is a linear
combination of the two normals. If the two \(D_9\) ends name the
same unordered dotted pair, both sets of seven facets and one common
foot facet meet at that foot. Simplicity gives at most eight facets
in the union of the two sets, and their union is spherical. The
rank-eight spherical diagrams containing \(D_7\) are \(D_7+A_1\),
\(D_8\), and \(E_8\); all other irreducible rank-eight diagrams are
paths. Each of the three admits exactly one deletion leaving \(D_7\),
as the finite diagram check verifies. Thus the two sets coincide.
Both endpoints lie in their common hyperbolic plane.

In fact the entire retained \(D_7\) two-face at a \(D_9\) diameter
end cannot contain the other diameter end. If it did, the tangent
vector \(H=rq-p\) would lie in the span of the first two orthonormal
stem coordinates. The hub (node 6) and leaf (nodes 7,8) projections
would be bounded by \(\sqrt{2/7}\) and \(\sqrt2/3\), respectively,
strictly below the compulsory thresholds
\(\sqrt6/(\sqrt7+1)\) and \(\sqrt7/(3+\sqrt2)\). This contradicts
the [three-pair compact polygon and Lannér comparison](compact_d9_third_edge_cap.md).
It therefore excludes the repeated \(D_9,D_9\) pair entirely.
It also excludes a repeated mixed pair directly: its \(E_8+A_1\)
end is one of the two physical feet, which lie on all seven of the
\(D_9\) end's retained walls. Together with the short-edge argument
in the \(E_8,E_8\) case, the two designated unordered dotted pairs
are distinct in every hypothetical chamber in scope. The plane
calculation below gives a separate check of the weaker product
inequality before using the terminal-edge obstruction.

Write \(A=\cosh\ell=1/y_1\), so \(1<A\le8/7\) and the two
endpoints have the same \(h_D^2=2A^2-1\). On each endwall line
in the plane, the corresponding endpoint has signed distance \(\pm R\)
from its foot with \(\cosh R=h_D/\sqrt{A^2-1}\). If both endpoints
lie on one line they have opposite signs because they are distinct.
Then \(\sigma^2/r=3-1/A^2\ge2\). On opposite lines, parallel
transport of their common tangent direction gives
\(\cosh\Delta=A\cosh^2R\mp\sinh^2R\). Equal signs would give
\(1+h_D^2/(A+1)<11\). Opposite signs give
\(\sigma^2/r=(A+1)(2A-1)/A\ge2\).

In the mixed case let \(p\) be the \(E_8+A_1\) end and suppose the
dotted pairs coincide. The \(D_9\) end \(q\) cannot lie on the old
singleton wall through \(p\), as its positive singleton half-time
would exceed its zero axial projection. Thus \(q\) lies on the
opposite wall containing the other foot \(p'\). Its \(D_7\) normals
vanish at \(p\); they must be seven of its eight \(E_8\) normals
since they are perpendicular to the singleton pair. The sole
deletion giving \(D_7\) is the middle tip, node 6 in flow order.
All seven planes contain \(q\), so its common diameter displacement
at \(p\) has \(E_8\) projection parallel to the middle-tip dual.
The long-tip axial projection is therefore at most \(1/\sqrt2\)
by the inverse Gram and \(\|H\|<1\).
But \(\cosh\Delta=A\cosh d(p',q)\), and the height of \(q\)
above its opposite wall is \(h_D=\sinh\ell\cosh d(p',q)\).
Thus \(s_E=h_Dr\le\sqrt{79}/77<3/25\), while the
[common singleton slab bound](compact_endpoint_scalar_gram_lp.md)
requires \(X_{\rm long}\ge1-2s_E>19/25>1/\sqrt2\).
This excludes the repeated mixed pair.

For \(E_8,E_8\), coincidence would identify both edges with the same
short common perpendicular. The distinct-pair theorem and the two
preceding cases now give \(\sigma_p\sigma_q\ge r/2\) for every
marked diameter pair, taking \(\sigma=s\) at the \(E_8+A_1\) end.
Thus every three-cell mixture obeys
\[
       2\bigl(S+2\,\mathrm{TT}_{D_9,0}-N_{D_9}\bigr)\ge11D.
\]
On mixed pairs the stronger individual bound \(s_E^2\ge16r^2/15\)
always holds. For any \(a>0\) the mixed contribution to
\(aS_D+S/a\), with \(S_D=2\,\mathrm{TT}_{D_9,0}-N_{D_9}\),
is also at least \(r/2\) by weighted AM–GM. On the two pure
cells it is at least \(ar/2\) and \(r/(2a)\) respectively.
The linear type-deficit bounds use these three coefficients and
\(r\ge11r^2\).
