# Sharing the cost of reversals between vertex classes

**Proposed, pending independent review.** These are additional geometric
comparisons for the unrestricted compact model in dimensions nine and
ten. They are not included in the [first reversal rows](compact_angular_reversal_costs.py).
No LP optimum or dimension bound is claimed.

Use the notation and the same incenter as in
[Reversing edges at large forks](compact_angular_reversal_costs.md).
In particular \(H\) is the height at a unit vertex, \(X_i\) the positive
height on the unit dual of a released wall, and
\[
                Z_{pi}=H_p^2-X_{pi}^2=H_q^2-X_{qj}^2
\]
the common **squared** projection height on an edge \(pq\) with reverse
release \(j\). All sums carry the same normalization by the sum of
squared vertex heights. At each vertex
\(H^2=\delta+\sum_T E_T\), where \(E_T\) denotes its energy in one
component and \(\delta=-z^2>0\). None of the estimates needs a lower
bound on the normalized ordinary mass.

## The classes and their demands

Use four disjoint classes of vertices.

| Class | Incident diagram |
|---|---|
| \(E\) | An \(E_8\) component with any complement |
| \(D\) | One \(D_n\) component |
| \(F\) | \(D_{n-1}+A_1\) |
| \(R\) | All remaining types |

Write \(M_B=\sum_{p\in B}H_p^2\).
For a specified release \(i\) in \(B\), write \(P_{Bi}\) for the
sum of \(Z_{pi}\) on those releases whose other endpoint is
**outside** \(B\). Use \(f\) for a fork center, \(l\) for the long
tip and \(o\) for the exterior singleton in \(F\). Number the
\(D\) stem from one at the long tip. The only other release needed
is node three of \(D_n\).

We will obtain
\[
                 \epsilon_B M_B\le\sum_i w_{Bi}P_{Bi}             \tag{1}
\]
with the following positive rational prices. Set
\[
  u=n-2,\quad v=n-3,\qquad
  d=\frac{u}{u+3}\frac{6u}{6u+5},\qquad
  g=\frac{v}{v+1}\frac{19v}{19v+20},\qquad
  e=\frac{85}{109}\frac{24}{25}.
\]

| Class | \(\epsilon_B\) | Nonzero \(w_{Bi}\) |
|---|---|---|
| \(E\) | \(6/23+e-1\) | \(w_{Ef}=e,\ w_{El}=14/23\) |
| \(D\) | \(9/23+d-1\) | \(w_{Df}=d,\ w_{D3}=9/23\) |
| \(F\) | \(2/7+g-1\) | \(w_{Ff}=g,\ w_{Fl}=6/7,\ w_{Fo}=3/7\) |

All prices are at most one. For positivity of the margins the first
is \(119/12535\). The other two increase with \(n\), and at nine
they are \(9/23+(7/10)(42/47)-1\) and
\(2/7+(6/7)(114/134)-1\), both positive.

### A third stem node in \(D_n\)

Releasing node three leaves \(A_2+D_{n-3}\). At another \(D_n\)
this identifies the same release. Indeed the branching part has
rank \(n-3\) and the other part is the initial segment of the stem.
The two attachments to \(D_{n-3}\) are at its unique long tip.
Their contribution to the projected negative product is \(2/4\).
On \(A_2\) even opposite attachments contribute \((2/3)/4\).
The inverse diagonal at the release is six. The exchanged normals
have negative product at least \(1/\sqrt2\) by the
[simply laced obstruction](compact_angular_reversal_costs.md#an-edge-with-the-same-release-at-both-ends).
Thus
\[
        \cosh L\ge6(7/10+1/2+1/6)=41/5,\qquad \tau_3=18/23 .
\]
At a matching release, the two terms \(\tau_3H^2-X_3^2\)
sum to at most zero. A mixed term is at most \(\tau_3 Z_{p3}\).
The same comparison at the fork uses \(\tau_f=6u/(6u+5)\)
from the first reversal argument.

For two unit duals with correlation \(k\) and heights \(S,C\), use
the [two-direction inequality](compact_angular_reversal_costs.md#why-these-costs-survive-normalization)
\[
       E_T\ge\alpha S^2+\frac{1-\alpha}{1-\alpha+\alpha k^2}C^2.
                                                                    \tag{2}
\]
For node three and the fork take \(\alpha=1/2,\ k^2=3/u\)
by the stem inverse. Sum (2) and use \(E_T\le H^2\) to obtain
the \(D\) row of (1). Node three avoids a transfer to \(F\)
which would occur for node two.

### An \(E_8\) with all its exterior directions

Let \(s=n-8\). An exterior release retains all of \(E_8\). Since
no larger spherical component contains it, every reverse endpoint
is again in \(E\). The outside diagram may change. Let \(A^2\) at
a vertex be the average of its \(s\) squared exterior heights, and
let \(S,C\) be the long tip and fork heights of \(E_8\).
Then \(A^2\le E_{\rm out}\), the sum of exterior energies.

On each exterior edge the \(E_8\) walls, and hence \(S\), are
unchanged. At each end continue along the long tip. A continuation
retains \(E_7\) together with the entire outside diagram. If its
new endpoint belongs to \(E\), this \(E_7\) must sit in the new
\(E_8\). The incoming node attaches at the long tip of \(E_7\)
and is orthogonal to every outside wall. Otherwise it would join
another component to the \(E_8\). Thus for each exterior direction
the polygon retaining \(E_7\) and the other outside walls has the
same four right angles used in the
[strip comparison](compact_angular_reversal_costs.md#a-strip-at-an-exterior-edge)
when both continuations match. This also covers a rank-two
dihedral complement of arbitrary label. Projection off the one
retained outside wall does not change the tip attachments.

Sum that comparison over all exterior edges and divide by \(s\).
Each good tip continuation is used at most \(s\) times since its
reverse identifies a unique tip. On a failed edge one failing
tip pays for both endpoints as in the original argument, and each
failure can be used at most \(s\) times. There is no exterior
failure. With \(t=4,\lambda=3,r_0=5/6\) in that comparison, this gives
\[
   \sum_E(A^2+36S^2/115)\ \ge\ (6/23)M_E-(14/23)P_{El}.
\]
The center release keeps the three paths \(A_4,A_2,A_1\) and
the outside diagram. In dimension ten a rank-two complement gives
four retained components with exactly one singleton, so a reverse
in \(E\) cannot have a two-singleton complement. A two-singleton
complement gives five retained components, impossible at a vertex
with only two components before release. Thus matching in \(E\)
forces the same component count and the same central release. The
[central estimate](compact_angular_reversal_costs.md#the-chosen-directions)
gives \(\sum_E C^2\ge (24/25)(M_E-P_{Ef})\).
Now use (2) with \(\alpha=8/25\ge36/115,\ k^2=3/5\), giving
the other coefficient \(85/109\). The sum of \(E_{E_8}\)
and \(A^2\) is at most \(H^2\). This proves the first row of (1).

### The remaining fork

For \(F\) use the [original strip](compact_angular_reversal_costs.md#a-strip-at-an-exterior-edge)
with \(t=2,\lambda=12/5,r_0=3/4\). Here \(A\) is the exterior
singleton height, \(S\) the long tip height and \(C\) the fork
height. Thus
\[
 \sum_F(A^2+16S^2/35)\ge (2/7)M_F-(3/7)P_{Fo}-(6/7)P_{Fl}.
\]
At the fork use \(\tau_f=19v/(19v+20)\). For (2) take
\(\alpha=1/2\ge16/35,\ k^2=1/v\), which proves the \(F\) row.

## Ordering the transfers

The target of each actual mixed reversal is restricted as follows.

| Source | Possible other classes |
|---|---|
| \(E\) | \(R\) |
| \(D\) | \(E,R\) |
| \(F\) | \(D,E,R\) |

Indeed a tip release in \(E\) retains \(E_7\), which occurs in
neither \(D\) nor \(F\). The center retains \(A_4,A_2,A_1\)
and at least one more component. A single \(D_n\) cannot leave
four components. In \(F\) the only way to leave four is at the
fork, giving \(A_{n-4}+3A_1\), which lacks the two nonsingleton
paths of the required ranks.

Node three of \(D_n\) leaves two components without a singleton.
Any release in \(F\) either retains a singleton or leaves only
\(D_{n-1}\). At the \(D_n\) fork the residue is
\(A_{n-3}+2A_1\). An opposite release in \(F\) would have to
leave \(A_{n-3}+A_1\) inside \(D_{n-1}\). It would delete a
degree-two stem node. The only such deletion splitting off a
singleton is node two, which leaves \(D_{n-3}\) with it.
These arguments do allow \(E\) at the other end. For example in
ten dimensions \(E_8+A_2\) can give \(D_7+A_2\) on deletion
of the medium leaf, and \(E_8+2A_1\) can give \(A_7+2A_1\)
on deletion of the short leaf. These are compatibility statements
only.

If \(R\) is absent, (1) first forces \(M_E=0\), then \(M_D=0\),
then \(M_F=0\). The same argument has a quantitative form that
does not presume any class absent. Define
\[
                Q_B=\sum_{p\in B}\sum_{j=1}^n Z_{pj}.
\]
Every charged orientation has just one reverse. Distinct source
directions use distinct reverse directions, even across different
source classes. The factors for a failed strip have already been
included in \(w\). Multiply (1) by \(1,\lambda_D,\lambda_F\),
where
\[
     \lambda_D=\frac{\epsilon_E}{2n},\qquad
     \lambda_F=\frac{\lambda_D\epsilon_D}{2n}.
\]
The weights decrease, and the sum of required charges is at most
\(Q_R+\lambda_D Q_E+\lambda_F Q_D\) by the table. Using
\(Q_B\le n M_B\) yields the homogeneous row
\[
 Q_R\ \ge\
 \frac{\epsilon_E}2 M_E+
 \frac{\lambda_D\epsilon_D}2 M_D+
 \lambda_F\epsilon_F M_F .                                      \tag{3}
\]
In particular this part of the argument requires positive squared
height mass outside the three classes, independently of the number
of vertices. The coefficients in (3) can be small.

## A stronger row on the existing observations

Take arbitrary nonnegative rational multipliers \(\lambda_B\)
for \(B=E,D,F\). Use a reverse descriptor \((c,T,j)\) from the
complete component schema, with released node \(j\) in \(T\).
Its total available projection weight is
\[
 Z_{cTj}=\mathrm{copies}_{c,T}-\mathrm{axis}_{c,T,j}.
\]
For each possible endpoint class \(K\in\{E,D,F,R\}\), set
\(a_{K,cTj}\) to the maximum of zero and the prices
\(\lambda_B w_{Bi}\) meeting both tests below.

1. Class \(K\) is allowed in the transfer table for source \(B\).
2. For at least one possible retaining multiset of the source
   release, the forest \(T-j\) is a submultiset and the difference
   has \(c-1\) connected components. Use all rank-two complements
   and the two-singleton complement of \(E_8\) when \(n=10\).

Dropping additional compatibility tests is valid because the
maximum can only increase. The bound is
\[
 \sum_{B=E,D,F}\lambda_B\epsilon_B M_B
 \ \le\ \sum_{K,c,T,j}a_{K,cTj} Z_{K,cTj},                      \tag{4}
\]
where the extra index \(K\) restricts the sum at the endpoint.
This charges one maximum per actual reverse slot. It avoids adding
the same available weight once for each potential source.

For implementation the class restriction needs no new observations.
For the large component itself the class is determined by \(c,T\).
The remaining directions of that class lie in outside occurrences
\(U\) of rank one or two. For either rank all nodes of \(U\) give
the same deletion type, hence the same prices. Their combined
projection weight, with \(T\) the designated large component, is
\[
       |U|\,\mathrm{pair}_{c,U,T}
            -\mathrm{retained\_forward}_{c,U,T}.
\]
Here the [ordered observations](compact_angular_retentions.md#two-observations-on-each-ordered-pair)
count a repeated outside singleton with its full multiplicity.
The large component occurs just once. The contribution of \(R\)
is the unrestricted one minus the three target contributions.
These same observations give \(Q_R\) in (3) by subtraction.
The dihedral pool is sufficient since the two released nodes
leave the same singleton for every label. Formula (4) does not
pair two independently optimized margins. Its proof sums over
the actual reverse edges before replacing their charges by maxima.

## Keeping the two ends together in the LP

The [implementation](compact_angular_strip_transfer.py) uses a
common distribution to impose (1) and allow the LP to choose the
relative prices. It also measures how much of the squared height
at each end points along the same edge.

Take every edge with at least one endpoint having a component of
rank at least \(n-2\). The remaining vertices and all their
incidences are still measured by the parent model. At one end let
\(a=(c,T,i,O)\) record the component count, the component containing
the released node, its position and the multiset of other components.
The retaining multiset is
\[
                R=(T-i)\sqcup O.
\]
Here \(T-i\) denotes its connected pieces. The case of a large
component is exhaustive because its complement has rank zero, one
or two. An exterior release there leaves the large component and
at most a singleton. For each resulting \(R\) allow **every**
reverse descriptor \(b=(d,U,j,P)\) with
\((U-j)\sqcup P=R\). This is the same deletion rule as for
[reversal costs](compact_angular_reversal_costs.md).
Both ends use the full spherical component schema. Labels at least
five on a dihedral component belong to one bin. Equality of these
recorded types is only a necessary condition on the actual walls.

For \(a<b\) use three nonnegative columns
\[
 z_{ab}=\sum Z,\quad x_{ab}=\sum X_{pi}^2,\quad
 y_{ab}=\sum X_{qj}^2 ,
\]
one contribution per edge, oriented from \(a\) to \(b\).
For \(a=b\) use both orientations and identify the equal sums
\(x_{aa}=y_{aa}\). Every sum has the parent normalization and
uses the same incenter. Use the same node numbering as at each
original vertex. Averaging over possible labelings, if used, is
performed on the whole observation. The \(a\)-end receives \(z,x\)
and the \(b\)-end receives \(z,y\). For a diagonal pair credit its
single descriptor just once, since both orientations were counted.

* At \((c,T,i)\) the available amounts are
  \(\mathrm{copies}_{c,T}-\mathrm{axis}_{c,T,i}\) and
  \(\mathrm{axis}_{c,T,i}\). All are used when \(T\) has rank
  at least \(n-2\).
* At \((c,T,U)\) count the end once for each occurrence of \(U\)
  outside \(T\). The amounts are
  \(|T|\mathrm{pair}_{c,T,U}-\mathrm{retained\_forward}_{c,T,U}\)
  and \(\mathrm{retained\_forward}_{c,T,U}\). Both are exhausted
  when either rank reaches \(n-2\).

Also charge \(y\) at the first end and \(x\) at the second to the
corresponding opposite-height sums, `reversed` for a node and
`retained_reverse` for each outside occurrence. Indeed the opposite
axis square equals the opposite squared vertex height minus \(Z\).
The same coverage conditions give equalities for all three sums.

In the other cases use upper bounds, since edges with neither end
covered contribute only to the parent totals. To obtain \(P_{Bi}\)
in (1) sum the corresponding \(z\)'s for reversals outside \(B\).
All departures in (1) are covered. Thus the three inequalities
share every receiving end, including its full set of outside
multiplicities. Summing the inequalities recovers (4) by charging
each actual receiving end at most its largest applicable price.

### An edge length with unequal endpoint prices

Let \(C\) be a lower bound on \(\cosh L\), at least one. If
\(v+w=L\) are the distances to the projection as before, then
for every \(t>0\)
\[
   t X_{pi}^2+X_{qj}^2
    \ \ge\ \frac{\sqrt{(t-1)^2+4tC^2}-1-t}{2}\,Z .
\]
Indeed divide by \(Z\), double, add \(1+t\), and minimize
\(t\cosh(2v)+\cosh(2L-2v)\). Writing this as
\(A\cosh(2v)-B\sinh(2v)\) gives minimum
\(\sqrt{A^2-B^2}\), with \(A=t+\cosh(2L)\) and
\(B=\sinh(2L)\). Apply the result to the sums at \(t=1/4,1,4\).
For equal descriptors \(t=1\) suffices by convexity of \(\sinh^2\).

For clarity the program bounds \(C\) without choosing a bijection
between equal retaining components. For each type \(D\) of rank
\(r\), at least
\[
 k_D=\max\{0,\#_D(T-i)+\#_D(U-j)-\#_D(R)\}
\]
occurrences receive attachments at both ends. Each contributes
at least \(1/(2(r+1))\) to the cross term of the projected-normal
formula. Both bonds have cosine at least \(1/2\), and the inverse
Gram entry between their attachment points is at least \(2/(r+1)\).
For the latter bound keep only the joining path, decrease its
bonds to simple ones and use the inverse of a path. This decreases
inverse entries by the nonnegative Neumann series. The path has
at most \(r\) nodes. The same argument gives monotonicity of
the inverse diagonals at the two releases.

Use the sum of these contributions in the
[projected-normal formula](compact_angular_reversal_costs.md#an-edge-with-the-same-release-at-both-ends).
The exchanged normals have negative product at least zero, or
at least \(1/\sqrt2\) if both released components are simply
laced. For the dihedral pool the diagonal is bounded below by
\(1/\sin^2(\pi/5)\). Take also the matching fork, center and third
stem bounds proved above wherever applicable. Radicals in lower
bounds are rounded down by integer square roots.

### Scope of the joint extension

In dimensions nine and ten the [mixed square](compact_angular_mixed_square.md)
uses the same directions on all components. The
[prism and section counts](compact_angular_prism_rigidity.md) use
the original incidence and walk weights. These constructions can
be performed simultaneously on any proposed chamber with no
restriction on the mass of any class. Preserve every parent
constraint and all 26 feature prices. In the eight-dimensional
control the general two-end identities and length checks apply.
The three additional demands are only imposed in dimensions nine
and ten. A control with empty classes cannot test their geometry.
The following tangent and \(E_7\) calculation are separate from
this implementation.

## An alternative strip with an exact tangent

This comparison also works for some smaller components. Suppose
that in each good exterior strip the two next outward unit normals
after projection have negative product at least one. Keep the
four right angles and the common tip height \(S\) as before.
For continuation lengths \(d,d'\) write \(e_1=\exp(-d)\),
\(e_2=\exp(-d')\), \(\bar e=(e_1+e_2)/2\) and \(d_*=-\log\bar e\).
The product of the normals gives
\[
 \cosh L\ge\frac{\cosh d\cosh d'+1}{\sinh d\sinh d'}
   =\cosh(2\operatorname{artanh} e_1+2\operatorname{artanh}e_2).
\]
By convexity of \(\operatorname{artanh}\) on the positive interval,
\[
         \sinh^2(L/2)\ge x=\frac{4\bar e^2}{(1-\bar e^2)^2}
                           =\frac1{\sinh^2 d_*}.
\]
Let \(Z\) be the exterior squared projection height and
\(s=S/\sqrt Z\le1\) by orthogonality. At one end take
\(H=\sqrt Z\cosh y,\ A=\sqrt Z\sinh y\), and similarly \(y'\)
at the other end, with \(y+y'=L\). Its continuation height is
\[
 U(y,e)=\frac{\sqrt Z}{2}
       \big[(\cosh y-s)/e+(\cosh y+s)e\big].
\]
This function is nonnegative and jointly convex for \(0<e\le1\).
Indeed its diagonal second derivatives are nonnegative. Writing
\(h=\cosh y\), the Hessian determinant multiplied by \(4e^4/Z\) is
\[
 2h(1+e^2)(h-s)-(h^2-1)(1-e^2)^2
 \ge (h-s)^2+1-s^2\ge0.
\]
Consequently the mean of the two squared continuation heights is
at least \(U(L/2,\bar e)^2\).

For \(1/3\le t<1\), put
\[
 b=\frac{4(1-t)}{(1+t)^3},\qquad c=b(1-t)/2,\qquad
 k=bt+\left(\frac{1-t}{1+t}\right)^2 .
\]
Then \(k+c\le1\) and \(b\ge k+c\). On the two ends of a good
exterior edge the following sum is nonnegative.
\[
           \sum_{\rm ends}\big(A^2+bS^2+cU^2-(k+c)H^2\big).
\]
In fact the mean of \(A^2\) is at least \(Zx\). Complete the square
in \(S\) to bound \(bS^2+cU(L/2,\bar e)^2\) from below by
\[
      \frac{bc\cosh^2 d_*}{b+c\sinh^2 d_*}\,Z\cosh^2(L/2)
      \ \ge\ \frac{bc(1+x)^2}{bx+c}\, Z .
\]
Using \(H^2=Z+A^2\), the remaining inequality follows from
\[
 [(1-k-c)x-k-c](bx+c)+bc(1+x)^2
      =b(1-k)\left(x-\frac{(1-t)^2}{4t}\right)^2 .
\]

For a class with a fixed number of exterior directions, sum and
divide by this number as above. Assume that the good continuations
reverse at the same tip and that the matching exterior edges preserve
the component and the tip height. A missing exterior reverse costs
at most \((k+c)Z\) for its one source. On a matching exterior edge
with a bad tip, the demand at each end is at most
\((k+c)(Z-S^2)\) since \(b\ge k+c\). Thus a failed tip pays for
both using its own projection. With \(A^2\) the exterior average,
\(P_o\) the exterior failure sum divided by the number of exterior
directions and \(P_l\) the tip failure sum, the row is
\[
              \sum(A^2+bS^2)\ge k M-(k+c)(P_o+2P_l).             \tag{5}
\]
This uses only the unit lower bound on the normalized wall product.
When a larger lower bound is available the earlier strip can give
a better comparison.

### A separate test for \(E_7\) in dimension nine

Consider all vertices with \(E_7\) as an entire component, allowing either a dihedral or
two singletons outside. The two exterior directions retain \(E_7\).
Any reverse still in this class preserves it. The long tip retains
\(E_6\) and the exterior diagram. To recover \(E_7\) it must attach
to one of the two length-two arms of \(E_6\), leaving the exterior
unchanged. With \(E_6\) central inverse diagonal 12, the inverse
entry between the two corresponding tips is \(12/9=4/3\).
Thus the projected negative product of the two distinct new walls
is at least \(3(4/3)/4=1\), using tip diagonal three in \(E_7\).
The walls are distinct by the two normal formulas of the original
strip. Their roles and the right angles are unaffected by the
choice of the length-two arm. Hence (5) applies with the two
complements combined.

Take \(t=5/8\), giving \(b=768/2197,\ k=597/2197\).
In \(E_7\) the central inverse diagonal is 24 by eliminating arms
of lengths \(3,2,1\), and the squared correlation with the long
tip is \(1/2\). A central release keeps \(A_3,A_2,A_1\) and the
outside diagram. With a dihedral complement it keeps only one
singleton, so a matching reverse cannot have two outside singletons.
With two singletons the reverse needs five retained components,
which is impossible with a single dihedral outside. In either
case the reverse in this class is again a central release.

With a dihedral outside the two attachments share at least
\(A_3,A_1\). With two singletons they share \(A_3,A_2\).
The two cosine lower bounds are respectively
\(24(707/1000+1/8+1/4)\) and \(24(707/1000+1/8+1/6)\).
Use central prices \(\tau=37/40,\ 919/1000\) in that order.
The exterior average is at most \(\eta E_{\rm out}\) with
\(\eta=1,\ 3/4\), since in the second case it is exactly half
the exterior energy. Apply (2) with \(\alpha=b/\eta\) to obtain
\[
       A^2+bS^2\le\eta(H^2-\beta C^2),\qquad
       \beta=\frac{\eta-b}{\eta-b/2}.
\]
In both cases \(\eta(1-\beta\tau)<597/2197\). Consequently
(5) and the two central comparisons require positive mixed charges
for any positive mass on this class. More precisely the sum of
\([k-\eta(1-\beta\tau)]M\) over the two complements is at most
\((k+c)(P_o+2P_l)+\sum\eta\beta\tau P_f\), with the last terms
using their respective complement classes.

There is a limitation to using this last test in (3). A mixed
exterior reversal can extend \(E_7\) to \(E_8\), while a mixed
\(E_8\) tip reversal can leave \(E_7\) untouched. Thus these
additional transfers can go in both directions. No elimination
of \(E_7\) from \(R\), or of the rest of \(R\), follows here.
