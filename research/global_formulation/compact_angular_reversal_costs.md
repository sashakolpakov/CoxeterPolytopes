# Reversing edges at large forks

Consider every vertex of one compact hyperbolic Coxeter chamber in
dimension nine or ten. The [rows](compact_angular_reversal_costs.py)
also apply in dimension eight for control. Keep the whole parent model
and its 26 free prices. The rows compare the two ends of an edge using
the **same retaining walls**. At a fork with one extra isolated wall
we also compare the two edges that leave an exterior edge in the same
polygon. No face needs to be Coxeter.

Use the [same incenter](compact_inradius_moments.md) throughout. Write
\(H=-z\cdot p\) at a unit vertex, \(f_i=-z\cdot n_i\) on its unit outward
wall normals and \(\delta=-z^2\). For one component \(T\), let \(C\)
be its inverse wall Gram and put
\[
 E_T=f^\top C f,\qquad X_i=(Cf)_i/\sqrt{C_{ii}}.
\]
These are the squared energy and the positive height on a unit dual.
Orthogonality gives \(H^2=\delta+\sum_T E_T\). With component count
\(c\), use the [original observations](compact_angular_model.md)
\(\mathrm{copies}_{c,T},\mathrm{energy}_{c,T},\mathrm{axis}_{c,T,i}\)
for the sums of \(H^2,E_T,X_i^2\) over occurrences. The divisor
\(\sum_p H_p^2\) is understood throughout.

## An edge with the same release at both ends

Let \(R\) be the retaining diagram on an edge of length \(L\), with
inverse Gram \(C_R\). Let \(u,v\) be the columns of negative products
of the two exchanged normals with \(R\), and \(\mu\) their negative
product with each other. If their inverse diagonals at the two
vertices are \(a,b\), projection off \(R\) gives
\[
 \cosh L=\sqrt{ab}\,(\mu+u^\top C_Rv),\qquad
 u^\top C_Ru=1-1/a .
\]
Indeed the projected normals have lengths \(1/\sqrt a,1/\sqrt b\)
and face opposite ways on the edge line. In particular \(\cosh L>1\).

If both components of the exchanged nodes are simply laced,
\(\mu\ge1/\sqrt2\). To see this, discard all untouched components
of \(R\) orthogonal to both exchanged walls. If \(\mu<1/\sqrt2\),
the remaining union has only simple bonds. It is nonspherical by
the two projected normals. Every nonspherical simply laced graph
contains an affine subdiagram by the [path and fork argument](compact_angular_sperner.md#examples-without-exceptions).
Such a subdiagram [contradicts compactness](compact_angular_affine.md).
The same argument allows arbitrary labels on the discarded components.

Write \(Z=H^2-X_i^2=J^2-Y_j^2\) for the common squared projection
height at ends of heights \(H,J\). If their distances to the projection
are \(v_0,w_0\), then \(v_0+w_0=L\) and
\(X_i^2=Z\sinh^2 v_0,\ Y_j^2=Z\sinh^2 w_0\).
The projection is on the segment by positivity of the two dual heights.
Thus \(X_i^2+Y_j^2\ge Z(\cosh L-1)\). For
\(\tau\le(\cosh L-1)/(\cosh L+1)\) this gives
\[
          (\tau H^2-X_i^2)+(\tau J^2-Y_j^2)\le0.                 \tag{1}
\]

### The chosen directions

In \(D_m\) number the stem from the long tip as \(1,\ldots,m-2\)
and put \(r=m-2\). The last stem node is the fork. The program
subtracts one from these indices. In \(E_8\) use index zero at the
center, then the arms of lengths \(4,2,1\) in order from the center.
The long tip has index four. In a path \(A_k\) the inverse Gram
entry at opposite ends is \(2/(k+1)\), by the tridiagonal recurrence.
In \(D_m\) the inverse entries on the stem are \(2\min(i,j)\),
as follows by eliminating the two short leaves. In \(E_8\) the
central pivot after eliminating the arms is
\(1-4/10-2/6-1/4=1/60\). The long tip then has inverse diagonal
\(8/5+60/25=4\) and inverse entry \(60/5=12\) with the center.

For an edge with the specified vertex class at **both** ends,
use the following bounds.

* In a full \(D_n\), releasing node two leaves \(A_1+D_{n-2}\).
  This identifies the release uniquely at the other end. Both
  attachments use the same singleton and the same long tip of
  \(D_{n-2}\), giving \(u^\top C_Rv=(1+2)/4\).
  Thus \(\cosh L\ge3+2\sqrt2\), and use \(\tau=7/10\).
* At the fork of \(D_m\), with no extra component or just one
  \(A_1\), the number of retained components forces degree three
  at the other end. Each attachment uses an end of \(A_{m-3}\)
  and two singletons. They share at least \(s=2\) singletons
  for \(m=n\) and \(s=1\) for \(m=n-1\). Consequently
  \[
    \cosh L\ge 2r(7/10+1/(2r)+s/4).
  \]
  Use respectively \(\tau=6r/(6r+5)\) and \(19r/(19r+20)\).
* For the \(E_8\) center at fixed \(c\), reversal again requires
  degree three. Each attachment uses ends of \(A_4,A_2,A_1\).
  The \(A_4\) is unique. They share the \(A_2\) unless an outside
  \(A_2\) is available, in which case they share the singleton.
  This uses only \(n-8\le2\). Hence
  \(\cosh L\ge60(7/10+1/10+1/6)=58\), and use \(\tau=24/25\).
  This includes the two-singleton complement and every rank-two
  complement in dimension ten.

## Paying for other ends

Sum (1) over matching edges once each. For any remaining release
the single term \(\tau H^2-X_i^2\) is at most \(\tau Z\), available
on the opposite direction. A second separate bound, given
\(\cosh^2 L\ge M\ge1\), is
\[
       \tau H^2-X_i^2\le\alpha J^2,\qquad
       \alpha=\frac{\tau}{1+(1-\tau)(M-1)} .                   \tag{2}
\]
In the [two-end square](compact_angular_endpoint_prices.md#exact-check-and-improvement-of-the-charges)
take rates \(1-\tau,\alpha\). Its lower bound on
\(((1-\tau)X_i^2+\alpha Y_j^2)/Z\) is at least \(\tau-\alpha\)
because \((1-\tau)\alpha(M-1)=\tau-\alpha\). This proves (2).

For a simply laced opposite component take \(M=\max(1,ab/2)\),
and otherwise use one. The release of node two of a full \(D_n\)
has the following improvements. Here \(a=4\).

| Opposite component | \(M\) | Justification |
|---|---:|---|
| \(A_1\) | \(13/5\) | A four between the exchanged walls would make the affine star with labels \(3,3,4\) at the old node. Thus \(4\mu^2\ge(3+\sqrt5)/2\). |
| \(A_2\) | \(24/5\) | The retained singleton contributes \(1/4\), so \(\cosh^2L\ge(16/3)(1/\sqrt2+1/4)^2\). |
| \(B_2\) | \(29/5\) | The singleton contributes \(1/(2\sqrt2)\). At \(\mu=0\) the squared cosine would equal one. Thus \(\mu\ge1/2\), giving \(8(1/2+1/(2\sqrt2))^2\). |
| \(I_2(k),\,k\ge5\) | \(15/8\) | The singleton contributes \(\cos(\pi/k)/2\), giving at least \(\cot^2(\pi/5)=(3+\sqrt5)/(5-\sqrt5)\). |
| \(D_{n-1}\) | \(58/5\) | Only the long tip can be released, giving \(8(1/\sqrt2+1/2)^2\). |

To charge either bound, let \(D,j\) be a possible opposite
component and released node. The components of \(D-j\) must
be a submultiset of \(R\). The difference \(O\) consists of
untouched occurrences. The opposite count is \(b_0=1+|O|\),
where \(|O|\) counts components. The generator uses every such
choice and omits the matching class of (1). For several outside
choices it takes the union of the resulting descriptions. A
dihedral label at least five is always pooled, including one
remaining after deletion inside \(H_3\) or \(H_4\). Deleting a
node of the pool always leaves one singleton. No label cutoff is
used. Coincidences of pooled descriptions are harmless because
each opposite direction has exactly one actual edge.

One can use all occurrences of \(D\) at count \(b_0\) for each
eligible \(j\). The two sums available are the mass for (2)
and the mass minus the corresponding axis for \(Z\). If \(O\)
is nonempty, choose a highest-rank \(U\) in it with multiplicity
\(h\). For (2) use \(\mathrm{pair}_{b_0,D,U}/h\) as mass instead.
When all nodes of \(D\) are eligible with this same \(O\), the
projection charge uses
\[
 \frac{|D|\,\mathrm{pair}_{b_0,D,U}
          -\mathrm{retained\_forward}_{b_0,D,U}}{h}.
\]
Indeed the [second observation](compact_angular_retentions.md#two-observations-on-each-ordered-pair)
sums the axes of the first occurrence over ordered distinct pairs.
Every actual occurrence with complement \(O\) is paid in full,
and all other charges are nonnegative. This remains true for
\(D=U\) with the ordered diagonal. For a proper subset of eligible
nodes retain the unrestricted projection charge on each such node.
An opposite direction is used at most once among the required
charges for a given row. Thus in either version the sum of the
charges dominates the sum of \(\tau H^2-X_i^2\) over the target.

## A strip at an exterior edge

Take \(T+A_1\) with \(T=D_{n-1}\), or \(T=E_8\) in dimension
nine. Use the exterior direction releasing the singleton and the
internal direction releasing the long tip of \(T\). Write \(A,S\)
for their respective dual heights at \(p\). The exterior edge
retains \(T\). Its other end \(q\) is matching if it too has
class \(T+A_1\), in which case the singleton is necessarily the
reverse release. At \(q\) write \(B\) for the exterior height.
The tip height \(S\) is common because the \(T\) walls and their
Gram are unchanged. Put \(Z=H^2-A^2=J^2-B^2\).

The two tip continuations lie in the polygon retaining \(T\) minus
its long tip. Call the exterior edge good when the exterior ends
and both continuation ends have class \(T+A_1\). In each continuation
the retained large component is \(D_{n-2}\) or \(E_7\), with one
extra singleton. The only way to regain \(T+A_1\) is to attach
at the same long tip, leaving this singleton isolated. Indeed
the long arm is unique on each of those retained diagrams, and
deleting either other leaf of \(T\) gives a different diagram.
The projection lengths of the exchanged tip walls off that large
component are \(1/\sqrt a\), with \(a=2,4\) respectively. All
four corners involved are right by the isolated singletons.

Write \(d,d'\) for the two continuation lengths and \(L\) for the
exterior length. In the polygon plane let \(w\) be the unit tangent
perpendicular to the exterior edge and pointing inside. This is
the same ambient vector at \(p\) and \(q\). The next two outward
unit side normals are
\[
          p\sinh d+w\cosh d,\qquad q\sinh d'+w\cosh d'.
\]
These follow by differentiating the two continuations at their
ends, using the right angles there. They cannot coincide since
\(p,q,w\) are independent and \(d,d'>0\). Hence the two original
walls are distinct. Their product is nonpositive, and their
identical attachment to the retained large component subtracts
\(1-1/a\) before normalization. Their normalized negative product
is therefore at least \(a-1\). This gives the stronger
[strip comparison](compact_angular_strip.md)
\[
  (\cosh L-1)\sinh d\sinh d'
       \ \ge\ a-1+\cosh(d-d')\ \ge\ a.                         \tag{3}
\]

At each good continuation the two exchanged walls have the same
attachment and are simply laced at their own vertices. Thus
\(\cosh d\ge a(1/\sqrt2+1-1/a)>2\), and likewise for \(d'\).
Write \(U,U'\) for the two final heights and \(D_0=\sqrt Z-S\ge0\).
The first satisfies
\[
 U=H\cosh d-S\sinh d\ge D_0\sinh d+\sqrt Z e^{-d},
 \quad
 U^2\ge D_0^2\sinh^2 d+\tfrac45\sqrt Z D_0 ,
\]
since \(2e^{-d}\sinh d=1-e^{-2d}\ge4/5\).
The same holds at the other end. Multiply \(A^2+B^2\ge
Z(\cosh L-1)\) by \(D_0^2(\sinh^2 d+\sinh^2 d')\) and apply (3).
The product is at least \(2aZD_0^2\). Thus for positive \(t\),
\(0<r_0\le1\), and \(0<\lambda\le\sqrt{2a}+4/(5t)\),
\[
 t(A^2+B^2)+(U^2+U'^2)/t
 \ge 2\lambda\sqrt Z D_0
 \ge 2\lambda\left[(1-r_0/2)Z-S^2/(2r_0)\right].             \tag{4}
\]
The last step is the square \((r_0\sqrt Z-S)^2\ge0\).

Sum (4) once per good exterior edge. The continuation heights
use distinct target vertices since reversing the unique tip at
each recovers its source. Their squared sum is bounded by the
whole target mass \(m\). If the exterior edge has a different
class at its other end, pay \(hZ\) for the one target endpoint,
where \(h=\lambda(1-r_0/2)\). If the exterior edge matches but
one tip continuation fails, one failing tip suffices to pay for
both ends. Indeed their combined demand is at most
\(2h(Z-S^2)\le2h(H^2-S^2)\), using \(1/(2r_0)\ge1-r_0/2\).
This last projection is available at the reverse of the failing
tip. Different exterior edges use distinct required directions.
Let \(P_0,P_1\) be the projection charges above with unit rate for
the exterior and tip releases, respectively. The resulting row is
\[
  (t+h)\sum A^2+\frac{\lambda}{2r_0}\sum S^2+
       (1/t-h)m+hP_0+2hP_1\ge0 .
\]
Here \(\sum A^2=\mathrm{retained\_forward}_{2,A_1,T}\). Use
\((t,\lambda,r_0)=(2,12/5,3/4)\) for \(D\) and \((4,3,5/6)\)
for \(E\).

## Why these costs survive normalization

For two unit duals of correlation \(k\) and heights \(S,C_0\), the
Gram inequality gives
\[
       E_T\ge\alpha S^2+\beta C_0^2,\qquad
       \beta=\frac{1-\alpha}{1-\alpha+\alpha k^2},\quad 0<\alpha<1 .
\]
Indeed the weighted two-direction operator has trace
\(\alpha+\beta<2\) and determinant \(\alpha\beta(1-k^2)\)
on their span, making one its largest eigenvalue. Include this
comparison with \(C_0\) the fork height and the following choices.
To see its scale, suppose only the indicated class is present and
use the **actual** mixed charges, which then vanish.

* For \(D_n\) take \(S\) at node two, \(\alpha=1/2\),
  \(k^2=2/r\). The required fraction of total squared height is
  at least \(7/20+[r/(r+2)]6r/(6r+5)>1\) for \(r\ge6\).
* For \(D_{n-1}+A_1\) take the tip, \(\alpha=1/2\),
  \(k^2=1/r\). The strip requires
  \(\sum(A^2+16S^2/35)\ge2m/7\).
  Together with the fork this requires a fraction at least
  \(2/7+[r/(r+1)]19r/(19r+20)>1\) for \(r\ge6\).
* For \(E_8+A_1\) take the tip, \(\alpha=8/25\),
  \(k^2=3/5\). The strip requires
  \(\sum(A^2+36S^2/115)\ge6m/23\).
  The corresponding fraction is at least
  \(6/23+(85/109)(24/25)>1\).

These comparisons do not depend on the size of the chamber or a
lower bound on the ordinary mass. They explain why a mixed charge
is needed. They do not exclude a mixture of classes or certify an
LP optimum.

## Control

The dimension-eight control uses the actual incenter, checks every
original wall and reconstructs the masses, energies, axes and ordered
pair observations in the exact root field. It uses the stored
norm-two Gram and root heights together, so the common rescaling
cancels in each energy and squared axis. It checks both retaining
descriptions and the common squared projection on every edge, then
evaluates the dimension-eight rows. The \(E_8+A_1\) strip and
dimension-ten complements are covered by the argument above.
The proposed comparisons await independent review.
