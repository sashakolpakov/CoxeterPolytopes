# The first quadrilateral and the retained chain

This is a proposed hand reduction for the compact problem. It uses
the original farthest vector throughout. The notation and the two
projection constructions (3), (3a) are in
[compact_projection.md](compact_projection.md). The angle comparison
is in [compact_wall_prices.md](compact_wall_prices.md).

The proposed conclusion for the connected diagrams is that
neither \(A_9\) in rank nine nor \(A_{10}\) in rank ten
can occur at the original farthest vertex. It is pending
independent source review. This conclusion does not cover
disconnected diagrams that have a large \(A\) component.

For the proof, separate the two possibilities at the light
end: the first two opposites coincide or differ. In the
first case the terminal five requires a comparison from the
other end, while the higher labels use the third and fourth
directions. In the second case the first quadrilateral below
controls two detached opposites. Equations (41)–(51) handle
attachments in rank ten. In rank nine use (54)–(57) for the
early attachments, (58)–(63) and the preceding finite-label
argument for the detached pair, and (64)–(70) for the two
last positions. Return to (57) for the sole outstanding double
and use (71)–(74) to conclude.

## The first quadrilateral

Take \(A_{N-1}\) with \(N=10,11\) in dimension 9 or 10, with at
most one extra isolated node. Orient the chain so the first five
coordinates of \(x\) have sum of squares at most \(1/2\).
Suppose the opposites \(c_1,c_2\) are distinct and neither contacts
any of \(n_3,\ldots,n_{N-1}\). Then in the polygon releasing 1,2
all three angles other than the original angle are right angles.
In particular each wall has just its own native contact,
\(c_1\cdot c_2=0\), and \(t_1t_2=K_{12}\). The opposite vertex
\(q\) of this quadrilateral satisfies
\[
                           -p\cdot q<3.06.
\]
This first step permits arbitrary finite and dotted labels.

In this polygon \(K=K_{12}\ge2/3\), and the squared projection
of \(x\) on its axes is at most \(N/(2(N-2))\le5/8\). In the
polygon comparison take \(z>.59\), \(r>2.2\). Already
\(2\arctan(.59\cdot2.2)+\arctan(.59/2.2)+2\arctan(.59)>\pi\).
There are four sides since the opposites are distinct. Write
\(q=Cp-V,\ S=|V|=\sqrt{C^2-1}\); then \(C\le13/3\).
The incident normals at \(q\) include the detached component
\(T=A_{M-1}\) on coordinates 3 through \(N\), where \(M=N-2\).

## A moved comparison in the original five coordinates

Write \(F(Y)=-(p-x)\cdot Y\). For a unit vector \(U\) in the
span of \(T\), suppose \((q-\rho U)/\sqrt{1-\rho^2}\) is feasible
and \(\rho\ge\lambda>1/\sqrt2\). Then
\[
 C\le \eta+x\cdot(V+\lambda U),\qquad \eta=\sqrt{1-\lambda^2}.
 \tag{1}
\]
Indeed \(\sqrt{1-\rho^2}+\rho x\cdot U\) decreases in this
range, and the same \(F\) is bounded by one on the entire chamber.
In particular, for any bond \(a,a+1\) in \(T\) having distinct
opposites at \(q\), construction (3) gives (1) with
\[
 k=\sqrt{\frac{a(M-a-1)}{(a+1)(M-a)}},\quad
 \lambda=\sqrt{\frac{2k}{1+k}},\quad
 \eta=\sqrt{\frac{1-k}{1+k}}.
\]
That construction checks all actual walls by positive combinations.
It works at an arbitrary vertex. The direction \(U\) lies in the
cone of the two corresponding dual vectors of \(T\).

Suppose \(U\) is a centering on \(T\) of a vector \(w\) supported
on its first \(t\le3\) coordinates. Write \(b=\sum w_l/M\).
Then \(|w|^2=1+Mb^2\), so
\[
          |b|\le B_t=\sqrt{\frac{t}{M(M-t)}},
          \qquad |w|^2\le\frac{M}{M-t}.
\]
Uncenter \(V\) on the first two coordinates, at cost
\(|V^\sharp|\le S\sqrt{N/M}\). To uncenter \(U\) globally add
\(b\) on all \(N\) coordinates. Thus the row in (1) is supported
on the first five coordinates, with the first two coefficients
\(V^\sharp+\lambda b(1,1)\) and the next \(t\) equal to
\(\lambda w\). Cauchy gives
\[
 C\le\eta+
 \sqrt{\left(\sqrt{\frac{N}{2M}}S+\lambda B_t\right)^2+
                 \frac{\lambda^2 M}{2(M-t)}}.             \tag{2}
\]
The same formula applies to an arbitrary prefix of length \(j\)
if \(M=N-j\) and \(j+t\) is within the chosen half. Replace
\(\lambda B_t\) by \(\lambda\sqrt{j/2}\,B_t\).

Apply (2) to a distinct bond among the first two of \(T\), using
\(t=a+1\). For \(M=8\) one can bound \((\eta,\lambda)\)
from above by \((.457,.890)\) or \((.382,.9242)\), respectively.
For \(M=9\) use \((.452,.893)\) or \((.373,.929)\).
All four right sides are below \(3.06\) at \(C=3.06\). Above
this threshold their derivatives are at most
\(\sqrt{5/8}\,C/S<1\).

## If the first three directions of \(T\) are tied

Let \(d=sq-v\) be their common opposite. In this paragraph number
the nodes of \(T\) locally from 1. Write \(b_0=|v_T|^2\) and
\(Q=|v_{T^\perp}|^2\), with the complement taken in \(q^\perp\).
The conditions are \(s^2=b_0+Q-1>0\) and \(q_a+Q<1\) on
deleting each of \(a=1,2,3\), where \(q_a\) uses just the
retained native chain. There is a native contact and at least one
deletion retains one. Hence \(Q<3/4\).

The outside diagram has rank at most three. Using its finite
inverse diagonals and at most one contact per component gives
the following superset of its possible costs below \(3/4\):
\[
 0,\quad 1/4,\quad 1/3,\quad 3/8,\quad 1/2,\quad 7/12,\quad
 \cos^2(\pi/5),\quad 2/3,\quad (5+\sqrt5)/10 .
\]
In \(I_2(m)\) a contact costs at least
\(1/(4\sin^2(\pi/m))\), excluding every \(m\ge6\).
For \(A_3,B_3,H_3\) the possibilities below the cutoff are,
respectively, \(3/8,1/2\); \(1/2\); and none.

There are just three necessary alternatives.

* A single native contact at 1 of label 5, \(Q=0\).
* A single native simple contact at 1, \(Q=\cos^2(\pi/5)\)
  from a label-5 contact to a singleton.
* A double bond at 1 and a simple bond at 3, \(Q=0\).

Here are details verifying this short list. For one simple contact
at \(h\) use \(b_0=h(M-h)/(2M)\). For \(h=1,2\) the maximum
retained costs are \(1/3,(M-2)/(2(M-1))\). For \(h\ge3\)
the maximum is \((h-1)(M-h)/(2(M-1))\), by deleting 1.
The strict cost tests with the displayed outside list leave the
second alternative above, wholly simple nonspherical subdiagrams,
or \(h=2,\ Q=1/2\). In the latter case the native three-node
path and the contacted outside component give an affine subset.
A wholly simple nonspherical diagram contains no Lannér diagram
and is likewise impossible.

For one heavy contact at 2 a double bond gives the affine star
and larger weights fail deletion 1. At \(3\le h\le M-2\) the
retained inverse diagonal on deleting 1 is greater than 2.
At \(M-1\) only a double bond survives deletion 1, with no
outside cost, and fails the total cost test. At 1, deleting 3
rules out labels at least 6. A double bond would require an
outside cost \(1/4\), giving the affine subset on the first
three nodes with that outside contact. This leaves the first
alternative. If there are two native contacts, their path must
contain 1,2,3, since otherwise a cycle survives a deletion.
There cannot be three. Two simple contacts give an affine cycle.
A heavy right contact would have to be at \(M-1\) by deleting 1
and then fails deletion 3. A heavy left contact with right
contact beyond 3 fails deletion 3 as well. Deleting 2 now leaves
only the third alternative.

For the third alternative, the retained cost at 2 is
\(1/2+(M-3)/(2(M-2))\) and \(s^2>1.6\). The axis at 2
gives (1) with \(\eta=.23,\ \lambda=\sqrt{1-.23^2}\) and
\(t=2\), which suffices in (2).

For the first two alternatives write \(r_i=-q\cdot n_i>0\)
for \(i=1,2\). Then
\[
 S^2=D_1r_1^2+2C_{12}r_1r_2+D_2r_2^2,\quad
 (D_1,C_{12},D_2)\ \ge\ (1.8,1.6,3.2)
\]
entrywise. For a native contact \(\beta\) at the first node
of \(T\), the spatial product of \(v_T\) against the tangent
part of the old \(n_2\) costs \(\beta(M-1)/M\). The outside
terms are nonnegative by inverse positivity. Thus
\[
                sr_2\ge\beta(M-1)/M                    \tag{3}
\]
unless \(d=n_2\). The old \(n_1\) has no contact to \(T\).

In the first alternative \(d\ne n_2\) by its label. Also
\(sr_1=-d\cdot n_1\ge1/2\). Using (3) and
\(s^2=2(M-1)\cos^2(\pi/5)/M-1\) gives \(S^2>18\)
for \(M=8,9\), contradicting \(C\le13/3\).

In the second alternative put \(\gamma=\cos(\pi/5)\), and let
\(f\) be the contacted singleton at \(q\).
Here \(s^2=(M-1)/(2M)+\gamma^2-1\).
If \(d\ne n_2\) and \(f\) contacts \(n_2\), the right side
of (3) increases by at least \(\gamma/2\), already impossible.
If \(f\) contacts \(n_1\) but not \(n_2\), it must be \(c_1\),
which then has only its native contact at 1. Indeed \(c_2\)
with just a contact at 1 would close 1 as well, and \(f\) is
orthogonal to the retained singleton if present. Its native
contact is at least \(\gamma\), since the native norm is
greater than one. Hence \(sr_1\ge\gamma^2\). Otherwise
\(sr_1\ge1/2\) by the old product gap. Using this latter
weaker estimate in both cases gives
\[
 S^2\ge\frac{D_1/4+C_{12}(M-1)/(2M)+
             D_2((M-1)/(2M))^2}{s^2}.
\]
For \(M=8\) this exceeds \(160/9\); for \(M=9\) it
exceeds \( (29/7)^2-1\), the corresponding sharper prefix cap.

Finally allow \(d=n_2\). Then \(f=c_2\), since a label 5
between \(c_1\) and \(n_2\) would fail the spherical replacement
deleting 1. Here \(r_2=s\) and \(r_2=\gamma s_2/C\), where
\(s_2=-p\cdot c_2\). The latter identity follows by projecting
\(p\) off the normals at \(q\), using that \(c_2\) is an
isolated node there and that \(n_2\) is orthogonal to all
the other new or retained normals except the first node of
\(T\), whose projection coefficient is zero because \(T\)
is detached. If \(c_2\) contacts \(n_1\) with weight \(a\),
then \(s_2^2=D_2(\gamma+a/2)^2+a^2-1\). Already \(a=1/2\)
would give \(C>13/3\). With \(a=0\) this gives \(C<3\).
This completes the moved comparison.

## Reading the other three angles

Let \(g\) be the projected cosine at \(q\). Splitting the
quadrilateral along its diagonal \(pq\) and using nonobtuse
angles at the two other vertices gives
\[
 \arccos g\ge
 \arctan(\cot\alpha/C)+\arctan(\cot\beta/C),\qquad
 \alpha+\beta=\arccos K=\theta.
\]
The two terms are minimized at equal splitting by convexity.
Hence \(C\ge\sqrt{(1+K)(1+g)/((1-K)(1-g))}\).
Any actual positive contact gives \(g\ge1/2\), and a shared
contact to an old singleton gives \(g\ge1/3\) by projection.
Either contradicts \(C<3.06\).

Each angle next to \(p\) has cosine at most
\[
 \frac{C^2\sin\alpha\sin\beta-\cos\alpha\cos\beta}
      {\sqrt{1+(C^2-1)\sin^2\beta}},
\]
with the two roles interchangeable. Indeed use the right-angle
upper bound at \(q\) and at the other neighbour in the two
triangle cosine rules. The quotient increases with \(C\);
equivalently both of the permitted upper angles at \(q\)
increase as \(C\) increases. At fixed \(\beta\) it increases
with \(\alpha\), so take \(C=3.06,\ K=2/3\).

Write \(A=C^2-1,\ L=(C^2-5)/6,\ d=|\sin(\beta-\theta/2)|\).
The numerator is \(H=L-Ad^2\). If \(H\ge1/2\), then
\(H^2\le L^2-A(L+1/2)d^2\). The squared denominator minus
\(4H^2\) is therefore at least
\[
 1+A/6-4L^2-A\sqrt{5/9}\,d+
                 A(2/3+4L+2)d^2>0 .
\]
The last quadratic has positive constant and negative
discriminant. For \(H<1/2\) the bound is immediate.
Thus both endpoint cosines are below \(1/2\), forcing them
to vanish by the projected product gap. All native extras are
excluded, and the normalized right-angle identity gives
\(t_1t_2=K\).

## Interior triples at any vertex

There is also a restriction that needs no energy cap. In an
\(A_r\) component with \(r\ge7\) at **any** vertex, suppose
three consecutive directions \(J=\{i-1,i,i+1\}\), none an
endpoint, have a common opposite \(d\). Then they are positions
2,3,4 from one end. The entire wall \(d\) has just one contact
at this vertex, of label 5 at that end, and it closes all four
first directions. In particular every triple lying at distance
at least two from both ends has a distinct bond to use in (1).

To prove this, a minimal nonspherical subset contains \(d,J\)
and at most one more node \(a\). A heavy contact at either
outer node of \(J\) fails deletion of the opposite outer node
since both neighbours remain. At the centre \(i\), one of
the two outer deletions leaves a path on at least four nodes
with \(i\) at its end, so labels 5 and above fail. A double
bond at \(i\) cannot be accompanied by a contact to either
neighbour since that would leave a cycle on one deletion.
The double bond alone gives the affine star on \(d,J\).

The minimal diagram therefore needs the extra node \(a\)
and a heavy bond \(d,a\). Indeed if \(a\) is outside the
component it has no old edge to \(J\), while inside it all
old edges are simple. A simple contact of \(d\) at either
outer node of \(J\) would already cost at least \(1/2\)
on deleting the opposite outer node, on top of the heavy
cost at \(a\). The sum is a lower bound even when the
retained paths join, by inverse positivity. A simple contact
at \(i\) with \(a\) outside the component gives an affine
subset for a double bond at \(a\); a label at least 5 fails
the same longer-path deletion since \(2/5+\cos^2(\pi/5)>1\).
If \(a\) is in the component and \(d\) contacts \(i\) as
well, the path from \(a\) to \(i\) omits an outer node of
\(J\), leaving a cycle when it is deleted.

Thus the minimal diagram is the path \(d,a,J\) in one order
or its reverse. A double bond would give finite \(B_5\).
Deleting the far end of \(J\) leaves a path of three with
heavy contact at its end, excluding labels at least 6.
If \(a\) has any further neighbour on the other side, this
same deletion leaves a path of four, excluding label 5 too.
Consequently \(a\) is terminal, with label 5. Its retained
cost on this deletion is \(3\cos^2(\pi/5)/2\). No other
contact can remain, and a contact to the deleted node itself
was excluded above. Deleting any of the first four nodes
leaves a spherical replacement. The projection of the original
base vertex off the replacement gives the corresponding actual
endpoint, proving the assertion about all four directions.

At the original light end in the claim, a tie on \(1,2,3\)
also forces the same pure terminal label 5. To check this,
use the three-deletion argument above with \(M=N=10,11\).
The original native norm exceeds one by (3b) of the projection
notes. This eliminates every single simple contact, since a
nonspherical wholly simple native diagram is impossible. The
one-heavy-contact and two-contact arguments are unchanged.
In the double-at-1, simple-at-3 alternative the retained cost
at 2 is at least \(15/16\), and \(s^2>1.6\). This gives
\(h_2>25.6\), whereas the first-two-coordinate cap gives
\(h_2\le160/9\). Only the pure terminal label 5 remains.

## A version for attached components

The following test keeps (1) without a detached chain. At any
actual vertex \(q=Cp-V\) take two unit duals
\(U_a=s_ap+w_a,\ U_b=s_bp+w_b\) in its tangent space, with
correlation \(k\ge1/2\). The signs here are chosen so that
the displacements from \(q\) are along the negatives of the
duals. Take \(\eta,\lambda\) as in (1) with this \(k\).
Let \(D(\xi)\) be any upper bound on \(x\cdot\xi\) valid for
the original vector. For instance take the dual norm for the
weighted quadratic budget on the chosen half, including any
foreign coordinates with weight one.

Find two nonnegative numbers \(b_a,b_b\) such that for
\(l=a,b\),
\[
     \lambda s_l+D(\lambda w_l+b_lV)\le b_l(C-\eta).
\]
Assume \(F(q)>\eta\), which is assured if \(C-D(V)>\eta\).
If
\[
 b_a<1,\qquad b_b<1,\qquad
 k-b_a b_b+\sqrt{(1-b_a^2)(1-b_b^2)}>0,
\]
these directions must be tied. Indeed the rows above imply
\(\lambda F(U_l)\le b_l(F(q)-\eta)\).
The three strict inequalities say exactly that
\((u b_a+v b_b)^2<u^2+2kuv+v^2\) for every nonzero
\((u,v)\ge0\). This follows by completing the square in
the two diagonal terms. A distinct pair would give (1)
with a unit direction in that cone, a contradiction.
The derivative step now uses \(|F(U)|<F(q)\le1\) for
every unit tangent vector, by timelikeness.

This uses only the Gram matrix at \(q\) and the coordinates
of its incident walls. It introduces no variables for its
unknown opposites. A connected set of forced ties cannot
have more than four nodes, and the interior-triple restriction
above applies to every \(A\)-component independently.

## An unrestricted \(B_9,B_{10}\) price

**Proposed claim.** In dimension nine or ten a component
\(B_r,\ r=9,10\), at the original farthest vertex has
\(e_B\ge .81\). Allow an old singleton in the remaining dimension.
The comparison includes arbitrary finite and dotted labels.

Number the simple stem first, with terminal double bond \(m,r\),
\(m=r-1\). For \(p_j=(1,\ldots,1,0,\ldots,0)\) with \(j\)
ones, the duals are \(\omega_j=\sqrt2 p_j\) for \(j<r\),
\(\omega_r=p_r\). All \(U_j=p_j/\sqrt j\).
Suppose \(e_B<.81\). Every actual point supported on these
coordinates, with hyperbolic cosine \(C\) from \(p\), gives
\(x\cdot W\ge\sqrt{(C-1)/(C+1)}\) on its unit direction \(W\).
Consequently \(C<181/19\).

### Separating the ends

For one of the following pairs there is a unit direction \(W\)
supported on the first \(j\) coordinates with \(x\cdot W\ge l\):
\[
 (j,l)\in\{(2,.6435),\ (3,.730),\ (4,.786)\}.
 \tag{4}
\]
For distinct opposites at 1 and 2 use (3) of the projection
notes with \(K=1/\sqrt2\), giving
\(x\cdot W\ge\sqrt{\sqrt2-1}\).
For a tie, deleting 1 leaves \(B_{r-1}\); its only possible
contact is simple at 2 by its inverse diagonals. The contact
at 1 must be positive by the native norm test (3b). When both
occur the contact at 1 has weight \(\beta\ge1/\sqrt2\)
since two simple contacts give an affine cycle. The wall height
squared is at least \(2\beta(\beta+1)\), with retained cost at
least \(1/2\) on deleting 1. This gives the same first bound.

For a lone native contact at 1 write \(B=\beta^2\), \(Q\)
for the outside cost. Then \(2B>1,\ B+Q<1\), and
\(t_2^2=(2B+Q-1)/B\). A label 6 gives an affine triple with
1,2. At label 5, \(Q\) is zero or \(1/4\). The latter gives
\(X_2>.66\); the former closes direction 4 with
\(t_4^2=2(2B-1)/B\) and \(X_4>.786\). For every label at
least 8, \(X_2\ge\sqrt{\sqrt2-1}\). At label 7, direction
2 closes and 3 does not. Construction (3a) on 2,3 gives
\[
 C^2=1+\frac{2B-1}{1-B}+
             \frac{2B/3}{4B/3-1}.
\]
This gives the middle bound in (4), using
\(.81174<B<.81175\) from \(8u^3+4u^2-4u-1=0\)
at \(u=\cos(2\pi/7)\).

Any unit direction in the terminal polygon on \(m,r\) has
projection norm at most \(\sqrt{j/m}\) on the first \(j\)
coordinates, since it is constant on the first \(m\).
At a point of this polygon with
\(Y=\sqrt{(C-1)/(C+1)}\), any such early product is at most
\[
         \sqrt{j/m}\,Y+\sqrt{1-j/m}\sqrt{.81-Y^2}
 \tag{5}
\]
when \(Y>.9\sqrt{j/m}\), by Cauchy. This bound decreases with
\(Y\) there and increases with \(j/m\). At \(C=7.05\) and
\(m=8\) it is below \(.643,.723,.785\), respectively.
Thus **every point of the terminal polygon has \(C<7.05\)**.
For the \(r\)-axis use \(r\) in place of \(m\); already
\(C=6.65,\ r=9\) gives bounds below \(.642,.716,.774\),
so \(C_r<6.65\).

### A comparison from the other end of the moved chain

At a vertex \(q\) of the terminal polygon retain
\(T=A_{m-1}\) on old nodes 1 through \(m-1\). In the application
its component at \(q\) is a chain with \(\ell=0,1,2\) new
nodes added at one end, still of type \(A\). Orient \(T\)
from that end. The three old directions of \(T\) at relative
positions 3,4,5 are at distance at least two from both ends of
the full chain. Thus one of the two intervening bonds has
distinct opposites, by the interior-triple argument above.
Use its construction (3), now based at \(q\). The resulting
point \((q-\rho U)/\sqrt{1-\rho^2}\) has
\(\rho\ge\lambda=\sqrt{1-\eta^2}\), with
\[
      \eta\le .357,\ .344,\ .332\quad
          \text{for }\ell=0,1,2\ \text{respectively}.
\]
Here \(\ell=2\) occurs only when \(m=8\).
The new point lies on the old singleton wall if present,
since the two released nodes were native.

For the unit dual at relative position \(t\) its squared
component perpendicular to \(T\) in \(q^\perp\) equals
\[
 \delta_t^2=1-\frac{2t(m-t)/m}{2(t+\ell)(m-t)/(m+\ell)}
            =\frac{\ell(m-t)}{m(t+\ell)}.
\]
Indeed the unnormalized dual projects to the dual of \(T\).
For adjacent positions \(\delta_{t+1}=k\delta_t\) where \(k\)
is their full correlation. Thus every unit direction in their
positive cone has perpendicular component at most \(\delta_t\):
the norm of \(aU_t+bU_{t+1}\) is at least \(a+kb\).
We may use \(\delta=0,.409,.5\) in the three cases.
Consequently \(-p\cdot U\le\delta\sqrt{C^2-1}\) with
\(C=-p\cdot q\). The new cosine is at least
\[
                (C-\lambda\delta\sqrt{C^2-1})/\eta.       \tag{6}
\]
The expression with \(\rho\) instead of \(\lambda\) increases
since \(\rho>\delta\). For \(\ell=0\) even \(C\ge3.89\)
contradicts \(181/19\). For \(\ell=1\) and \(C\ge\sqrt9+\sqrt8\)
use \(\lambda<.95\), again giving a contradiction.
In the case \(\ell=2\) below the only nonold node of the extension
has normalized projection of height at most \(\sqrt{C^2-9}\)
off \(T\) and the old singleton. The remaining extension node is
the old singleton and has height zero. Thus replace
\(\sqrt{C^2-1}\) in (6) by \(\sqrt{C^2-9}\). For
\(C\ge\sqrt9+\sqrt8\) the numerator is increasing, and
\(\lambda<.95\) gives a lower bound above \(10\) for the new
cosine.

### The terminal polygon with distinct opposites

Here \(K=\sqrt{m/r}\ge\sqrt{8/9}\). The two sides opposite
\(p\) must intersect since disjointness would give
\(C\ge\sqrt3\sqrt{(1+K)/(1-K)}>7.05\) at a feasible
perpendicular endpoint, by (10) of the projection notes.
At their vertex \(q\) write \(g\) for the projected cosine.
The diagonal angle inequality above gives
\[
 C\ge(\sqrt r+\sqrt m)\sqrt{(1+g)/(1-g)}.
\]
Hence \(g<.19\), both actual walls are orthogonal and they
cannot share a contact to the old singleton. The two endpoint
cosines are below \(.31\). For the last assertion use the
previous endpoint proof with \(C=7.05,\ K=\sqrt{8/9}\),
\(A=C^2-1,\ L=((1-K)C^2-(1+K))/2,\ b=.31\).
The squared denominator minus \(H^2/b^2\), for \(H\ge b\),
is at least
\[
 1+A(1-K)/2-L^2/b^2
 -A\sqrt{1-K^2}\,d+A(K+(L+b)/b^2)d^2>0.
\]
Again the discriminant is negative.

Write \(c_m,c_r\) for the actual opposites. Neither contacts
the other's removed node. At \(r\), the retained diagram
\(A_m\) allows one extra native contact, which by the inverse
diagonals must be at \(1,2,m-1\). The possible weight is
\(1/2\), also \(1/\sqrt2\) at 1. A simple contact at \(h\)
contributes an endpoint cosine at least
\[
 \frac{h/r}{\sqrt{2m/r}\sqrt{1-h(m-h)/(2m)}}.
\]
This is at least \(1/\sqrt r>.31\) for \(h=2,m-1\).
Only position 1 remains.

At \(m\) a single extra native contact can be at any \(h<m\)
with \(q_T=2h(m-h)\gamma^2/m<1\), where \(\gamma\)
is its weight. The actual removed weight \(\beta_m\) is at
least \(\cos(\pi/5)\). To see this, a zero removed weight
would leave just one native contact. At 1 the native squared
norm is at most one. At \(h\ge2\) a simple contact gives an
affine subset on the new wall and \(n_{h-1},\ldots,n_r\):
at \(n_h\) the two simple leaves cost \(1/4\) each and the
remaining \(B\)-tail costs \(1/2\). A double contact there
gives the affine star. A removed weight \(1/2\) alone likewise
gives the affine star with neighbours of \(m\); with a simple
extra it gives an affine cycle. A double extra is possible only
at \(1,m-1\). At 1 the path through \(n_m,c_m,n_1,n_2,n_3\)
has the affine labels \(3,4,3,3\). At \(m-1\) the axial cap
already fails since
\[
          C_m^2=\frac{2m(\beta_m+h\gamma/m)^2}{1-q_T-Q},
 \tag{7}
\]
with \(Q\) the old singleton cost. Finally a double removed
weight gives the affine \(4,4\) path to \(n_r\).

Similarly \(\beta_r\ge\cos(\pi/5)\). Zero leaves insufficient
native norm at 1. A simple removed contact gives the affine
path on \(c_r,n_r,n_m,n_{m-1},n_{m-2}\), and a double one
gives the affine \(4,4\) path. Thus a double extra at 1 fails
\(C_r<6.65\) by
\[
 C_r^2=\frac{r(\beta_r+\sqrt2\gamma/r)^2}
                  {1-2m\gamma^2/r-Q}.
\]
For \(c_m\), (7) eliminates any double extra and all simple
extras at \(2\le h\le m-2\), since \(q_T\ge3/4\) in the
latter range. At \(h=m-1\), (7) gives \(C_m^2>44\).
In the plane the normalized projection of \(c_m\) has squared
height \(C_m^2-1\), since the corresponding endpoint angle
is right. The other projected height squared is at least
\(K^2/(1-K^2)=m\) by (3). The fourth vertex would have
\(C^2\ge C_m^2+m>7.05^2\).

The only remaining attachment to \(T\) is therefore a simple
contact at 1. Both walls cannot use it since their projected
product magnitude would be at least
\((m-1)/(m+1)>.19\). If the attaching wall also contacts the
old singleton, the contact is simple: already \(Q=1/2\)
violates the axial cap at either wall by the same formulas.
This gives precisely the three possible extensions of \(T\)
used in (6). When \(\ell=2\), the other projected wall is
orthogonal to the attaching projection and has height squared
at least \(m\ge8\). Since \(C^2\) is one plus the sum of
their squared heights, the claimed \(\sqrt{C^2-9}\) bound
follows. The moved comparison now excludes all cases.

### A common terminal opposite

Let the weight at \(r\) be \(a\). If zero, deleting \(r\)
allows just one native contact, which fails the native norm or
affine tests just given. Thus \(a>0\) is finite. There is at
most one other native contact at \(h\le m\), of weight \(b\).

If there is none, \(a\ge\cos(\pi/5)\) by the affine tests
at \(r\). The endpoint \(q\) on axis \(m\) has
\[
               C_m^2=\frac{ma^2}{1-a^2-Q}>3.89^2 .
\]
If \(h=m\), then
\(C_m^2=2m(b+a/\sqrt2)^2/(1-a^2-Q)>3.89^2\)
using even \(a,b\ge1/2\). In both cases \(T\) is detached,
contradicting (6).

If \(h<m\), deletion of \(m\) requires
\(a^2+2h(m-h)b^2/m+Q<1\). Thus \(b=1/2\),
\(h=1,m-1\), and \(a=1/2,1/\sqrt2\). The double bond
at \(r\) is affine with the original double bond. A simple
one with \(h=1\) gives the same affine five-node path as before.
For \(h=m-1\), deletion of \(r\) gives
\[
 C_r\ge\frac{r/2+(m-1)/\sqrt2}{\sqrt2}>6.65 ,
\]
which contradicts (5) on the last axis. This proves the
proposed price.

## An unrestricted \(D_9,D_{10}\) price

**Proposed claim.** Under the same dimension and outside
assumptions, \(D_r,\ r=9,10\), has \(e_D\ge .78\). Put
\(m=r-2\) and number the spins \(+,-\). The duals on the
stem are still \(\sqrt2 p_j\). The spins have duals
\((p_{r-1}\pm e_r)/\sqrt2\).

Suppose \(e_D<.78\), so every point supported on this component
has \(C<89/11\). The initial estimates (4) are unchanged:
deleting 1 leaves \(D_{r-1}\), whose spin diagonals are at
least 4, and whose only diagonal below 4 is 2 at the new
first node. Each of the two polygons releasing \(m\) and a
spin still has the first \(m\) coordinates equal. Apply (5)
with \(.78\) replacing \(.81\) and \(m\ge7\). At \(C=6.63\)
the three upper bounds are below \(.634,.719,.785\).
Consequently every point of either polygon satisfies
\[
                            C<6.63 .                       \tag{7a}
\]
For distinct opposites it must be a quadrilateral with
orthogonal actual opposites: a positive actual product
magnitude or disjoint projected sides would require
\(C\ge\sqrt3\sqrt{(1+K)/(1-K)}>6.63\) at a feasible point,
since \(K=\sqrt{m/r}\ge\sqrt{7/9}\).

### The moved vertex on axis \(m\)

Write the actual opposite as \(d=sp-v\). Let its contacts
have weights \(\beta\) at \(m\), \(a,b\) at the two spins,
and \(\gamma\) at \(h<m\) if present. There is at most one
such \(h\), since the replacement is spherical. Set the
corresponding terms to zero when absent. Put
\[
  q_L=2h(m-h)\gamma^2/m,\quad q=q_L+a^2+b^2+Q<1,\qquad
  C_m^2=\frac{2m(\beta+h\gamma/m+(a+b)/2)^2}{1-q},
 \tag{8}
\]
where \(Q\) is the cost at the outside singleton. Let
\(T=A_{m-1}\) on the old nodes 1 through \(m-1\).

If \(T\) is detached at a vertex of either terminal polygon,
the moved construction gives \(C<.395(89/11)\). For \(A_7\)
use its central triple as before. For \(A_6\), some bond
among 2,3,4 is distinct: otherwise the four old nodes
2,3,4,5 and their common wall would be a minimal nonspherical
subset. A heavy contact on any of them fails deletion of one
of 2,5, since the opposite deletion leaves the contact at an
interior node of \(A_4\). Hence (6) applies with \(\delta=0\)
and \(\eta\le .395\).

First suppose \(\gamma=0\). We detail the consequences of
the detached bound \(C_m^2<10.22\).

* With \(\beta>0\) and a spin contact, the case of two simple
  contacts is an affine triangle. Otherwise even the smaller
  of \((\beta,a)=(1/\sqrt2,1/2),(1/2,1/\sqrt2)\) in (8)
  exceeds the bound. The same is true for contacts at both
  spins and \(\beta=0\), as two simple spin contacts would
  give an affine cycle.
* For just one spin contact and \(\beta=0\), weights \(1/2\)
  and \(1/\sqrt2\) give affine subsets on the last \(D_8\)
  and \(D_4\), respectively. The spin inverse diagonal of
  \(D_l\) is \(l/2\). Label 6 gives an affine three-node
  path, and label 7 or greater gives
  \(C_m^2\ge(m/2)a^2/(1-a^2)>10.22\).
  At label 5 a positive \(Q\) likewise violates (8).
  With \(Q=0\) the same wall closes \(m-1\), since its
  retained cost there is \(3a^2/2<1\). The axial cosine
  squared there is \((m-1)a^2/(2-3a^2)>100\), impossible.
* For just \(\beta>0\), a simple or double contact gives an
  affine star using the old neighbours of \(m\). By (8)
  only \(r=9,\ \beta=\cos(\pi/5),\ Q=0\) remains.

### A contact on the retained stem

Suppose \(\gamma>0\). The diagonal test gives \(\gamma=1/2\),
or \(1/\sqrt2\) at \(h=1,m-1\). We claim
\(\beta\ge\cos(\pi/5)\).

If \(\beta=0\) and there is no spin contact, \(h=1\)
fails the native norm test. For \(h\ge2\) a double contact
gives an affine star, and a simple one gives an affine subset
on \(d,n_{h-1},n_h,\ldots,n_m,n_+,n_-\).
Indeed the tail after \(h\) has inverse diagonal 2 at its
first node, also when the remaining three-node diagram is
\(A_3\) and its middle node is first. If a spin is contacted,
a simple left and simple spin contact give an affine cycle.
A double left contact costs too much. A heavy spin contact
requires exactly \(1/\sqrt2\) at that spin and \(h=1,m-1\)
by \(q<1\). At 1 the double spin contact still gives the
affine \(D_4\) attachment, and at \(m-1\) formula (8) exceeds
the cap (7a).

At \(\beta=1/2\), a simple left contact gives an affine cycle.
A double bond at 1 gives the affine path
\(n_m,d,n_1,n_2,n_3\), and one at \(m-1\) violates (7a)
by (8). For \(\beta=1/\sqrt2\) one needs a spin contact
to avoid the affine star using both spins. But then
\[
 C_m\ge
 \frac{\sqrt{2m}\,(1/\sqrt2+1/(2m)+1/4)}
      {\sqrt{1-(m-1)/(2m)-1/4}}>6.63.
\]
This proves the claimed lower bound.

Now (8) excludes a double left contact, any spin contact,
and \(2\le h\le m-2\). For this last test the smallest
lower bound is at \(m=7,h=2\), where it is greater than
6.66. Thus \(h=1,m-1\) and the left contact is simple.
If \(Q>0\), only \(h=1,\ Q=1/4\) can survive (7a).
At the moved vertex on \(m\), \(T\) is therefore extended
at that end by \(\ell=1\) or 2 nodes of type \(A\).
The second extension node, if present, is the old singleton.
Use the same orientation, \(\delta_t\), and cosine formula
(6) as for the \(B\) proof, now with \(m=7,8\).

* For \(h=m-1\), \(C_m>6.1\). Use full positions 3,4,5
  of the chain of length \(m\). There is a distinct bond,
  with \(\delta\le .472,\ \eta\le .357\).
  This contradicts \(89/11\) in (6).
* For \(h=1,\ell=1\), \(C_m>4.35\). Use the old relative
  positions 3,4,5, now full positions 4,5,6. On bond 4
  of \(A_7\) use \(\delta<.354,\eta<.357,\lambda<.935\);
  on bond 4 of \(A_8\) use
  \(\delta<.378,\eta<.334,\lambda<.95\).
  On bond 5 use \(\delta<.294,\eta<.3821,\lambda<.95\).
  Each distinct bond contradicts \(89/11\) in (6).
* For \(h=1,\ell=2\), \(C_m>5.8\) and \(m=7\).
  On the same three relative positions in \(A_8\), use
  \(\delta<.479,\eta<.344\) on bond 5, or
  \(\delta<.379,\eta<.374\) on bond 6.
  Again either distinct bond suffices.

If those three positions are tied, the interior-triple
argument forces a pure label 5 at the opposite end of the
extended chain. This end is \(n_{m-1}\). Write \(R=7,8\)
for the full rank, \(c=\cos(\pi/5)\). Against the old \(n_m\)
that wall would require
\[
 \sqrt{2Rc^2/(R+1)-1}\,
       \frac{\sqrt{C_m^2-1}}{\sqrt{2m}}\ge cR/(R+1).
\]
This is (3) at the moved vertex; all other contributions
to the spatial product are nonnegative. The wall cannot be
\(n_m\) itself since that old bond is simple. Substitution of
\(C_m<6.63\) and \(m\ge7\) contradicts the inequality for
both ranks. Hence all cases with \(\gamma>0\) are excluded.

### The last pure central alternative

It remains to handle \(D_9,\ d=sp-c\omega_m\),
\(m=7,\ c=\cos(\pi/5),\ s^2=14c^2-1\).
It does not close either spin, since the retained cost there
is \(4mc^2/r>1\). Thus both polygons on \(m\) and a spin
are quadrilaterals, with actual opposite products zero by
(7a). Each spin wall must contact \(T\). Otherwise \(T\)
is detached at the fourth corner of that quadrilateral,
and the lower bound \(\sqrt{(1+K)/(1-K)}>3.99\) contradicts
the detached bound \(.395(89/11)\).

Deleting a spin leaves \(A_8\). Its inverse diagonals show
that the only retained native contact is at \(k=1,2\) with
weight \(\delta=1/2\), or \(k=1,\delta=1/\sqrt2\).
The spin's own weight \(u\) is at least \(c\): zero fails
the native norm, \(1/2\) gives an affine cycle or the affine
path through the double bond at 1, and \(1/\sqrt2\) gives
the affine attachment on the last \(D_4\).

Writing \(B=c^2\), orthogonality to \(d\) requires
\[
 (14B-4.5)u^2-2k\delta u+
 (14B-1)(2k\delta^2-1+Q)-4Bk^2\delta^2=0 .
\]
The left side increases for \(u\ge c\). For a double bond
at 1 it is already positive at \(c\). At 2 only \(Q=0\)
is allowed by the retained cost, giving \(.99<u<.996\).
For a simple contact at 1 it is positive at \(c\) if
\(Q\ge1/2\); at \(Q=1/4\) the root lies strictly between
\(\sqrt3/2\) and \(.9<\cos(\pi/7)\). With \(Q=0\)
one has \(1.11<u<1.13\). These interval tests use only
endpoint substitution with \(2.23606<\sqrt5<2.23607\).

The two spin walls are distinct, since neither has a
contact to the other spin. For their two indices \(k\le l\),
their mutual product magnitude with sign reversed must equal
\[
 R_k R_l-\frac{k(m-l)}{2m},\qquad
     R_k=\frac{mu+k}{\sqrt{2m(2mB-1)}}.
\]
Indeed the components perpendicular to \(U_m\) on the
two spin nodes are orthogonal, and the old \(A_{m-1}\)
inverse supplies the last term. Both \(R\)'s lie between
\(.82\) and \(.84\). If \(k=1\) this puts the contact in
\((0,1/2)\), and at \(k=l=2\) it is negative. Both are
impossible, completing the proposed \(D\) estimate.

## Excluding the terminal five with one other component

**Proposed claim.** Suppose the original farthest vertex has
components \(T+A_1\), with \(T=A_r,B_r,D_r\), \(r=8,9\).
Orient an \(A\) chain from either end, a \(B,D\) stem from
its simple long end. No opposite can have just a label five
at node 1 as its entire contact with \(T\). We allow every
contact to the remaining singleton \(S\). The claim is
at the full energy cap \(|x|^2<1\). Its additional inputs
are the rank prices and the Coxeter-face comparison specified
below. No flag hypothesis is used.

Write \(w=\cos^2(\pi/5)=(3+\sqrt5)/8\),
\(v=X_S\), \(t=\tanh L_S\), \(e_T=|x_T|^2\).
The .773 prices for
[\(A_8\)](../../results/compact_wall29_20261223.json),
[\(B_8,D_8\)](../../results/compact_wall30_20261223.json),
[\(A_9\)](../../results/compact_wall27_20261223.json) and
[\(B_9,D_9\)](../../results/compact_wall28_20261223.json)
allow one additional old node. Thus \(v^2<.227\).
Write the proposed wall as
\[
 c=\sqrt{a+\lambda^2}\,p-\sqrt w\,\omega_1-\lambda n_S,
               \qquad a=D_1 w-1 ,
\]
where \(D_i=C_{ii}\) for the inverse old Gram \(C\).

### The amount charged to the singleton

We first show
\[
      t^2\ge\frac1{1+4a},\qquad
      v^2\ge b=J\left(\frac1{\sqrt{1+4a}}\right)^2.         \tag{13}
\]
For \(\lambda>0\) use shadow on the singleton, giving
\(t^2\ge\lambda^2/(a+\lambda^2)\).
For \(\lambda=0\) we show that its opposite is pure.
Its outside cost is less than
\(.227(3+.227)/(1+.227)^2<.487\), by the
[contact bound](compact_wall_prices.md#two-consequences-of-the-same-projection).
This proves purity in \(B,D\). In \(A\) only a simple contact
at an end is possible, of cost \(Q\ge4/9\). Its wall height
\(s_S\) satisfies
\[
           Q<s_S^2\le(1-Q)H(.227)<.85.
\]
At the near end the shadow \(s_S^2 t_1^2\ge Q\) fails
since \(t_1^2=a/(1+a)<.152\).
At the far end the negative product with \(c\) is
\(s_S\sqrt a-\sqrt w/(r+1)\), strictly between zero
and \(1/2\). This proves purity. Thus in all three types
with \(\lambda=0\), \(s_S\sqrt a\ge1/2\), giving (13).

In \(A_8\), \(b>.227\) already. In \(A_9\) we have
\(b>.215\), and in \(B,D\) we have \(b>.147\).
If \(\lambda^2\ge1/2\), the stronger shadow bound exceeds
\(T(.227)\) even at \(a=2w-1\). If \(\lambda=1/2\),
the three normals \(S,c,n_1\) form \(H_3\).
Their face is Coxeter by Borcherds' theorem. The inverse
diagonal at \(S\) is \((5+\sqrt5)/2\), so the
[face comparison](compact_face_distances.md#a-distance-matrix-for-each-heavy-pair)
gives
\[
             \frac{5+\sqrt5}{2}v^2\le |x|^2-b_{n-3}.
\]
Here \(b_j\) is a universal lower bound on farthest-vertex
energy in dimension \(j\). The price .505 for dimension
seven in the face comparison and .47 for dimension six
below both contradict \(v^2>.147\).

For the .47 price use the
[inherited component prices](compact_marked_wall.md#inherited-inputs-and-scope)
at an ordinary farthest vertex of a compact Coxeter six-polytope.
Smaller outside ranks are allowed. One rank six suffices, as do
\(3+3\), any three components with one rank at least
three, \(2+2+2\) by \(3(\sqrt3-\sqrt2)/2\), and four
or more by \(2(2-\sqrt3)\).

* In \(5+1\) the singleton would cost less than .022.
  Apply the [reciprocal bound](compact_distance_paths.md#a-reciprocal-lower-bound)
  on both ends of \(A_5\), giving projections above .60.
  Their correlation is \(1/5\), so their energy exceeds
  \(2(.60)^2/(1+1/5)\). Other rank-five types suffice
  individually.
* In \(4+2\) the rank four costs below .38, leaving only
  the pure common data \(A_4,H_4\). The dihedral costs
  below .161, with no outside contact by the complete
  [low list](compact_projection.md#rank-two-below-p_0).
  Substituting in that list leaves only the two orders
  of the label pairs \(\{3,7\},\{4,5\}\). The other
  squared tangent maxima are above .48, whereas
  \(T(.161)<.48\). The \(A_4\) height times any of
  the remaining heights lies strictly between zero
  and \(1/2\). For \(H_4\) take the squared tangent
  in \((.72,.73)\) at the five end and the dihedral
  squared tangent in \((.235,.31)\), available in
  each order. The sum \(R\) has
  \(\min(R,1/R)>.95>T(.47)\), impossible by (3)
  of the projection notes.

### A radius cap on the remaining directions

It follows that \(\lambda=0\). The fourth direction
is closed by \(c\), since deletion 4 leaves a retained
cost of \(3w/2<1\). Write \(q\) for this endpoint,
\[
     C_4=-p\cdot q=\sqrt{\frac{w C_{14}^2/D_4}{1-3w/2}},
       \qquad q=C_4p-\sqrt{C_4^2-1}\,U_4 .
\]
At \(q\) the incident components are \(H_4,R,A_1\),
where \(H_4=(c,n_1,n_2,n_3)\) and \(R\) consists
of the remaining nodes of \(T\). Every wall closing
one of the directions of \(R\) at \(q\) must be
orthogonal to all of \(H_4\), since its replacement
is spherical and \(H_4\) has no connected spherical
extension. The singleton is the only possible foreign
contact. Denote its cost by \(Q\).

Every unit point \(Z\) of the section releasing \(R\)
has \(-p\cdot Z=C_4(-q\cdot Z)\) because the old normals
of \(R\) are still perpendicular to \(p\). Its displacement
at \(p\) is supported on \(T\), so (1) of the projection
notes and (13) require
\[
  -q\cdot Z<\frac{2/b-1}{C_4}<
  \begin{cases}
     2.98& T=B_r,D_r,\\
     2.53& T=A_9 .
  \end{cases}                                            \tag{14}
\]
For direct checks \(C_4=2+\sqrt5\) in \(B,D\), and
\(C_4^2=.3w/(1-3w/2)\) in \(A_9\). The rightmost
comparisons use the exact \(b\) of (13).
All subsequent directions are numbered locally in \(R\).
We use the ordinary cut and shadow tests at \(q\) and
the full radius cap (14). We do **not** assume maximality
there or require the native norm alone to exceed one.

Write \(s\) for a new wall height at \(q\), \(q_i\)
for the retained cost on deleting \(i\), and
\(h_i=t_i^2/(1-t_i^2)=s^2/(1-q_i)\) when it closes
that axis. All old nodes outside the released section
are retained in making the comparison points. We
also test products against the original removed wall
\(n_4\). With native spatial vector \(V\) at \(q\),
the negative product is
\[
        g=\mu s+V\cdot n_4,\qquad
        \mu=\sqrt{(C_4^2-1)/D_4}.                        \tag{15}
\]
In \(B,D\), \(\mu^2=1+\sqrt5/2\). In \(A_9\)
we have \(1.42<\mu<1.43\).

### Distinct bonds in the small sections

We record a common calculation. At any distinct pair
of axes of correlation \(K\), construction (3) in the
projection notes gives a point with cosine at least
\(\sqrt{(1+K)/(1-K)}\). For \(K=1/\sqrt2\),
(14) rules out disjoint projected sides by (10) in
those notes. At their intersection let \(C_*\) be
the cosine from \(q\), and \(G\) their projected
negative product after normalizing. Write their
unit normals as \(s_i q-\sqrt{1+s_i^2}V_i\) and
\(s_j q-\sqrt{1+s_j^2}V_j\). Then
\[
    C_*^2\ge\frac{1+K}{1-K}\frac{1+G}{1-G},
       \qquad V_i\cdot V_j\le\frac{C_*^2-1}{C_*^2+1}.
                                                               \tag{16}
\]
Indeed \(s_i s_j\ge G+(V_i\cdot V_j)(1+s_i s_j)\);
substitute into the exact formula for the squared corner cosine
\(C_*^2=1+(s_i^2+s_j^2+2Gs_i s_j)/(1-G^2)\).
In particular \(s_i^2,s_j^2\ge1\), since
each spatial radius is at least \(K\).

A positive endpoint cosine is at least \(1/\sqrt6\)
in the \(B_4\) first bond and \(D_4\) fork bonds, and
at least \(1/4\) in the two middle bonds of \(A_5\).
For \(D_4\) the smallest occurs on deleting a leaf
and contacting another leaf. In the remaining \(A_3\)
the row toward the centre gives
\((1/2)/\sqrt{2(1-1/4)}\). For \(B_4\) the corresponding
side on deleting 1 is \(B_3\) rooted at its first node,
where a simple contact gives cosine at least \(1/\sqrt2\).
On deleting 2 the first node is isolated. For \(A_5\)
the longest remaining part is \(A_3\) rooted at an end,
giving \((1/4)/\sqrt{(3/2)(1-1/3)}=1/4\).
These are the [projected endpoint cosines](compact_wall_prices.md#the-same-distance-in-every-pair).

If this cosine is \(g_i>0\), the inward tilt of \(V_i\)
from its own axis has sine \(g_i/\sqrt{1+s_i^2}\),
at least \(g_i/\sqrt{C_*^2-1}\). The two projected rays
have the order of their own axes by cut and shadow.
Thus a positive tilt would force
\[
      V_i\cdot V_j\ge K\sqrt{1-d^2}+\sqrt{1-K^2}d,
         \qquad d=g_i/\sqrt{C_*^2-1}.
\]
At the above minima for \(g_i\) and the respective
upper values 2.98 and 2.53 for \(C_*\), this exceeds
the second bound of (16). The endpoints are right.
Also \(G<.21\) in \(B,D\) and \(G<.05\) in \(A\).
With zero tilt, contacts in each native component
after deleting the two nodes belong to only one of
the two walls, since the bond is an edge of a tree.
Any shared singleton contact would add at least \(1/4\).
Thus \(G=0\), and the axial tangents multiply to \(K\).

### The remaining \(D_5\) and \(B_5\)

In \(D_5\) the two stem positions 2 and 3 must tie,
since a distinct bond gives a cosine at least
\(\sqrt3+\sqrt2>2.98\). Deleting 3 leaves \(A_2\)
and the two spins. Deleting 2 leaves a singleton and
\(A_3\). There is at most one contact on each side
of the bond. We need \(h_i<2.98^2-1<7.89\).

* For two contacts an all-simple cycle is impossible.
  A heavy contact at 1 can only coexist with a simple
  spin, with the weight at 1 equal to \(1/\sqrt2\).
  Deletion 3 costs \(11/12\) and \(s^2>1.33\).
  A double at 2 with a simple at 3 gives
  \(q_3\ge2/3,\ s^2>5.32\). With a simple spin use
  \(q_3\ge11/12,\ s^2>3\). Increasing a weight
  only raises the estimates. A heavy spin with a left
  contact requires the latter at 2, with the spin
  double, giving \(q_3\ge5/6,\ s^2>2.66\).
* For a single heavy, a double at 1, 2 or a spin
  makes an affine subset. At 3 a heavy fails deletion
  2. A five at 2 gives \(q_3\ge4w/3,\ s^2\ge4w-1\).
  A five at a spin gives \(q_2\ge3w/2,\ s^2\ge5w/2-1\).
  Both exceed the cap. Larger labels fail sphericity.
* Single simple contacts at 2 or 3 have affine subsets.
  At 1 the only possible positive height occurs at
  \(Q=w\), giving \(h_3=(w-1/2)/(1-w-1/3)>12\).
  At a spin the only possible \(Q\) is \(1/2\).
  The trivalent node has two simple leaves and one
  arm ending in a double, of contribution \(1/2\).
  This is affine.

Only the five at 1 without foreign cost remains.
It closes 3 and misses a spin. Formula (3a) on those
directions has \(h=2w-1,\ M=2w/3,\ m=2w/5\).
It produces a feasible point of cosine
\(\sqrt{1+h/(M-h)+m/(h-m)}>2.99\), a contradiction.

In \(B_5\), positions 2 through 5 must all tie, by
the same distinct-bond estimate. They and the new
wall must make a minimal nonspherical diagram.
Deleting 5 permits at most one stem contact. A
contact at 5 can only be simple by deleting 2.
With no such contact a heavy on 2 or 3 fails deletion
5, a heavy at 4 fails deletion 2 and a simple alone
makes the affine tail. A contact at 1 alone misses
the required minimal diagram. With a simple at 5
the affine path through \(2,3,4,5\) forces a contact
there, necessarily a simple at 2 since the cycle must
contain all four positions. This gives
\(s^2\ge1+5/4+\sqrt2-1,\ q_4\ge3/4\), exceeding (14).

### The remaining \(D_4\) and \(B_4\)

In \(D_4\), if two leaves have opposites distinct
from the central opposite, the two leaf walls are
pure on \(D_4\) by zero tilt, distinct, with equal
tangents. Clearing the singleton from their pair
gives contact \(G=(h-1)/2>0\), with \(h\) the
common squared axial sine. Their correlation is
\(1/2\), so disjointness would give cosine at least
3, and (16) rules out \(G\ge1/2\).
Thus they share the singleton, both with simple
contacts since any higher weight gives \(G>1/2\).
It follows \(G=1/3,\ h=5/3\). The removed weights
have square \((1+h)(3/4)/2=1\), impossible.

All four tied would make \(D_4\) plus one wall
minimal nonspherical. Only a single contact could
occur by deleting a node off any path between two.
A simple gives a spherical or affine diagram,
a double at a leaf gives the affine attachment
and heavier alternatives fail a deletion or the
radius cap. Thus the centre ties exactly two leaves.
A lone simple leaf would need \(1/2<Q<5/8\), with
no such singleton cost, a double is affine, and a
five gives \(h_i>16.9\) on deleting another leaf.
At the centre simple is affine and heavier weights
fail a deletion. For two contacts the path must
contain both tied leaves. Deleting the centre and
each tied leaf shows that only weights \(1/\sqrt2,1/2\)
can survive the cap, with \(Q=0\). A five at a leaf
would already give retained cost at least \(3w/2\)
on deleting the other leaf. We have
\(s^2=1/2+1/\sqrt2\). The negative product (15)
with the original \(n_4\) is now
\[
    \sqrt{(1+\sqrt5/2)(1/2+1/\sqrt2)}-L,\qquad
    L\in\left\{\frac{1/\sqrt2+1/2}2,\
                \frac1{\sqrt2}+\frac14,\
                \frac12+\frac1{2\sqrt2}\right\}.
\]
The three choices correspond to which leaf is the
original first node of the retained \(D_4\).
The last two give gaps \((.64,.65),(.74,.75)\).
The first gives \((.99540,.99543)\), strictly
between \(\cos(\pi/32)\) and \(\cos(\pi/33)\).
These intervals follow by squaring with
\(2.2360679<\sqrt5<2.2360680\) and
\(1.4142135<\sqrt2<1.4142136\). The cosine
separation uses \(3.14159<\pi<3.14160\) and
\(1-x^2/2\le\cos x\le1-x^2/2+x^4/24\).

In \(B_4\) nodes 2,3,4 tie. Deleting 4 allows
one stem contact at most. Deleting 2 bounds the
weight at 4 by \(1/2\). Without that contact
a simple at 2 or 3 gives the affine tail, a
heavy at 2 or 3 fails a deletion, and a lone
contact at 1 fails by the same height and
deletion tests as for an end of \(D_4\).
A simple at 4 gives the affine path on all four
old nodes unless accompanied by a contact at 1
or 2. This companion is simple by deleting 2 or
4 respectively, and \(Q=0\). At 1 we get
\(s^2=1/2+1/\sqrt2\) and (15) gives the last
gap of the \(D_4\) test. At 2 we get
\(s^2=1+\sqrt2,\ q_2=1/2\).
This wall misses node 1, and hence the first
bond has zero tilt and \(t_1t_2=1/\sqrt2\).
The wall on axis 1 has only its own native
contact, with possible singleton cost \(Q'\).
Write \(h=t_1^2/(1-t_1^2)\in(1.52,1.53)\).
Its negative product (15) is
\[
             \sqrt{1-Q'}\big(\mu\sqrt h-
                                \sqrt{(1+h)/2}\big).
\]
The parenthesis is in \((.66,.69)\). For
\(Q'=0\) or \(1/4\) the product is in
\((1/2,1/\sqrt2)\), and for \(Q'\ge1/2\)
it is strictly between zero and \(1/2\).

### The remaining \(A_5\)

On a distinct bond 2,3 or 3,4 the two squared
axial sines sum to less than \(2.53^2-1\).
Since the tangents multiply to \(1/\sqrt2\),
\[
         h_3+\frac{h_3+1}{h_3-1}<2.53^2-1,\qquad
                        1.7<h_3<3.7.
\]
If both bonds are distinct then \(t_2=t_4\).
The two axes in the 2,4 polygon are pure after
clearance, since their extras lie on the outer
ends. The walls are distinct by these disjoint
native supports. As for \(D_4\), the product
\(G=(h_2-1)/2\) is positive and now below .37.
This forces a shared simple singleton contact
without any other retained contact. Even one
additional retained contact of cost \(1/4\)
would give \(G\ge1/\sqrt6\). Hence \(G=1/3\)
and \(h_2=5/3\). The removed weight squared is
\((1+h_2)(3/4)/(8/3)=3/4\), an affine
attachment to an old simple bond.

If just one bond ties, reverse the chain for
this paragraph so that 2,3 tie. The absence
of tilt toward 4 restricts the common wall to
native positions 1,2,3. For one contact
\(\gamma\) at \(j\) we have
\[
  1+h_3=\frac{j^2\gamma^2}{3(1-q-Q)},\qquad
  q=\begin{cases}4\gamma^2/3&j=1,2,\\0&j=3.\end{cases}
\]
Deletion 2 requires \(Q<1-3\gamma^2/2\)
for \(j=3\). The only possible nonzero weights
are simple, double or five, since a contact
survives with an old neighbour. Substituting
\(\gamma^2=1/4,1/2,w\) and \(Q=0,1/4,1/2,w\)
when allowed gives \(h_3\le1\) or \(h_3>5\).
For two contacts one is at 3 and one at 1 or
2. The simple cycle is affine. All remaining
choices give \(h_3\ge(1/\sqrt2+3/2)^2-1>3.87\)
or fail deletion 2.

Finally let 2,3,4 all tie. Two native contacts
would leave any heavy bond internal on a path of
five after deleting 3, while all-simple would
give an affine cycle. For one contact at 1
or 5, deletion of the far tied node costs
\(3\gamma^2/2+Q\). Comparing with
\(s^2=5\gamma^2/3+Q-1>0\) leaves only a pure
five. At 2 or 4 the bond is simple by valence,
with \(s^2=Q-1/3,\ q_{\rm far}=1/2+Q\),
impossible. At 3 a double gives the affine star,
a five fails the radius cap and a simple leaves
just \(Q=1/2\), \(s^2=1/4\).
In the original orientation the product (15)
is \(\mu s-\gamma(6-j)/6\).
At the two ends this is negative or in
\((.28,.31)\), and at the middle it lies in
\((.46,.47)\). This finishes the terminal-five
exclusion.

## A forced contact or tie at the light end of a connected \(A_{10}\)

**Proposed claim.** At the original farthest vertex of type
\(A_{10}\), orient as in the first quadrilateral so that
\(\sum_{a=1}^5 x_a^2\le1/2\). The first two opposites
must tie or one of them contacts nodes 3 through 10.
This uses the full
cap \(|x|^2<1\) and the [heavy pair price](compact_face_distances.md).
No restriction is imposed on the remaining walls.

Suppose otherwise. The first quadrilateral above makes the
first two walls pure on their own nodes.
First suppose the third opposite contacts neither 1 nor 2.
It is then distinct from both by its support.
Clear \(n_4,\ldots,n_{10}\) from
the third wall and normalize, calling the result \(c_3\).
Its squared length before normalization is positive by spherical
replacement. In this section \(c_1,c_2\) are actual walls but
\(c_3\) can be a projected wall. Write \(c_i=s_i p-\beta_i\omega_i\) with
\(\omega_i=\sqrt{D_i}U_i,\ D_i=2i(11-i)/11\),
\(s_i^2=D_i\beta_i^2-1,\ t_i=s_i/\sqrt{1+s_i^2}\).
The first quadrilateral gives
\[
 c_1\cdot c_2=0,\qquad t_1t_2=\sqrt P,\qquad
 P=K_{12}^2=9/20,\quad Q=K_{23}^2=16/27,\quad K_{13}^2=PQ .
\]
Write \(f=t_2^2\), so \(s_1^2=P/(f-P)\).

The simple roots are \(n_i=(e_i-e_{i+1})/\sqrt2\). Uncenter
a spatial vector \(V\) supported on \(U_1,U_2,U_3\) by adding
a constant to set the last eight coordinates to zero. Then
\[
 x\cdot V=x\cdot V^\sharp,\quad
 |V^\sharp|^2=|V|^2+\tfrac38(V\cdot U_3)^2,\quad
 \sum V^\sharp=\sqrt{33/8}\,(V\cdot U_3).
\]
In particular the squared projection of \(x\) is at most \(11/16\)
on this space. Every feasible unit \(Cp-V\) supported there
therefore has \(C\le27/5=5.4\), by \(F(Cp-V)\le1\).

### The second label

Write \(s=s_2,\ b=\beta_2^2\). We first show
\[
 s<3.1,\qquad b=\cos^2(\pi/8)\quad\text{or}\quad
                  b>1,\ f\ge.7248.                       \tag{17}
\]
The height bound follows from the first quadrilateral above
since its opposite corner has squared cosine
\(1+s_1^2+s^2<3.06^2\).

The simple label fails the norm test. Four gives an affine
star and six gives an affine path. For label five clear
\(n_2,n_3,n_4\) from \(c_2\) as in the
[Schur comparison](compact_schur_distances.md).
The squared length is \(1-3b/2\). The spatial part has
uncentered coefficients \(\sqrt{2b}(1,1/4,1/4,1/4,1/4)\).
Thus \(F\) on the projection is at least
\(s-\sqrt{5b/4}>.16>\sqrt{1-3b/2}\), impossible.

For seven take \(\alpha=1/(2(1-b))\) and project \(n_1\)
off \(n_2,c_2\). This gives \(n_1+\alpha n_2+\alpha\beta_2 c_2\)
of square \(1-\alpha/2<0\). After division by \(\alpha\)
the spatial coefficients, with the sign convention \(sp-V\),
uncenter to \((\sqrt2(2b-1),1/\sqrt2,1/\sqrt2)\).
The negative-square Schur comparison requires
\[
 \sqrt{b(D_2b-1)}
 \le\sqrt{(1-b)(4b-3)}+\sqrt{(2b-1)^2+1/2}.
\]
For \(.81174<b<.81175\) the left side exceeds \(1.159\)
while the right is below \(1.1585\).

For all finite labels at least nine, use the heavy pair
\(c_2,n_2\) with price \(b_8=.595\). The spatial part of
\(c_2+\beta_2 n_2\) uncenters to
\(\sqrt{2b}(1,1/2,1/2)\), so we need
\[
      \sqrt{D_2b-1}-\sqrt{3b/2}\le\sqrt{.405(1-b)}.
\]
This fails already at \(\sqrt b=.9396<\cos(\pi/9)\)
and the left side increases. In the dotted case the same
sum has negative square, giving instead
\(\sqrt{D_2-1/b}\le\sqrt{3/2}+\sqrt{1-1/b}\).
Thus \(1-1/b\ge(25/11-3/2)^2/6\), proving (17).

### Orthogonality at 2,3

Put \(t=s_3\) in this paragraph and
\(g=-c_2\cdot c_3=st-\sqrt{Q(1+s^2)(1+t^2)}\).
We show \(g=0\). In every projection below, positivity
of the coefficients verifies all the other actual walls.
All resulting points have spatial support on the first
three duals, so the cosine cap \(5.4\) applies.

For \(g>1\), the feasible unit \((c_2+g c_3)/\sqrt{g^2-1}\)
has cosine \(C=(s+gt)/\sqrt{g^2-1}\le5.4\). Hence \(t<5.4\).
Since \(\sqrt{Q(1+1/s^2)}>.808\) and
\(\sqrt{1+t^2}-t>.0918\), we have
\[
 g/s<.192t-.074,\qquad
 C>\frac{t+1/(.192t-.074)}{\sqrt{1-1/g^2}}.
\]
For \(t\ge4\) the numerator increases and exceeds \(5.44\).
Below 4 the numerator exceeds
\(2/\sqrt{.192}+.074/.192>4.94\), and the denominator
is below .886 by \(g<3.1\cdot.694\). Both are impossible.

For \(0<g<1\) project \(p\) off the pair. The first
inequality of (16), with \(K=\sqrt Q\), forces \(g<.59\).
Since \(c_2\) is orthogonal to the cleared chain, positivity
gives \(g\ge1/2\) by the actual product gap.
We get \(st\ge(\sqrt Q+.5)/(1-\sqrt Q)>5.51\) and
\[
                     s^2+t^2+st\le21.12 .
\]
In fact \(s>1.76,\ t<3.46\). Otherwise for \(s\le1.76\)
raise \(t\) to equality in this bound. This increases \(g\),
but the new product \(u=st\) is at most
\(1.76(\sqrt{84.48-3(1.76)^2}-1.76)/2<6.10\)
by monotonicity on this branch. At equality the function
\(u-\sqrt{Q(22.12-u+u^2)}\) increases and is below
.5 at \(6.10\), a contradiction.

Thus \(.904<s_1<1.215\) by the right angle at 1,2.
Write \(m=-c_1\cdot c_3\), positive since \(t_1t_3>K_{13}\).
Then
\[
 m/t=s_1-\sqrt{PQ(1+s_1^2)(1+1/t^2)}
 \le1.215-.516\sqrt{1+1.215^2}\sqrt{1+1/3.46^2}<.371.
\]
Here the expression increases in \(s_1\) wherever positive.
In particular \(m<1.285\). If \(m^2+g^2<1\), project \(p\)
off all three walls. The squared cosine is
\[
    1+s_1^2+s^2+\frac{(t+m s_1+gs)^2}{1-g^2-m^2}>5.4^2
\]
by \(m\ge.5\) and \(t+.5s\ge\sqrt{2\cdot5.51}\).
If \(m^2+g^2>1\), project \(c_3\) off \(c_1,c_2\) and normalize.
The cosine is at least
\[
        \frac{(1/.371+.904)m+.88}{\sqrt{m^2+.59^2-1}}>5.4
\]
even at \(m=1.285\). All zero Schur complements are impossible
by compactness. This proves \(g=0\).

### The dotted alternative

Now \(t_3^2=Q/f\), and
\[
   m^2=\frac{PQ(1-f)^2}{(f-P)(f-Q)}.
\]
For \(f\ge.7248\) this decreases and \(0<m<.75\).
In fact the third wall has no retained contact. To see this,
if it contacts \(j\ge4\) with weight \(\delta\) then this
is its only contact there by sphericity. Its retained cost
and actual weight at 3 are
\[
       q_0=\frac{(j-3)(11-j)}4\,\delta^2,\qquad
       a_3=\sqrt{1-q_0}\,\beta_3-\frac{11-j}{8}\delta.
                                                               \tag{18}
\]
These follow by clearing the retained \(A_7\). Since
\(m\sqrt{1-q_0}\ge1/2\) we need \(q_0<5/9\), hence
\(\delta=.5,\ j=4,10,\ q_0=7/16\) and \(m=2/3\).
Substitution into the decreasing expression for \(m^2\)
gives \(.735<f<.738\), so \(1.07<\beta_3<1.09\).
Then (18) gives \(0<a_3<.5\) at 4 and
\(1/\sqrt2<a_3<\cos(\pi/5)\) at 10. Thus the third
wall is actual without projection.

If \(m=.5\), then \(f^2-(589/36)f+12=0\),
so \(.7695<f<.7698\). This gives
\(1/\beta_3^2=D_3(1-Q/f)\in(1.002,1.006)\).
But \(c_3+\beta_3 n_3\) has \(F\)-value at least
\(s_3-\sqrt{5/2}\,\beta_3>.24\) by uncentering.
Its length is below .078, impossible.

Thus \(m=1/\sqrt2\), giving \(252f^2+13f-144=0\)
and \(.73057<f<.73059\). Project \(p\) off \(c_1,c_2,c_3\)
and normalize to \(q=Cp-V\). This is the vertex on those
walls and \(n_4,\ldots,n_{10}\). In particular the latter
form a detached \(A_7\) with first unit dual \(U'_1\). Write
\(r=-q\cdot n_3\). Directly,
\[
 C^2=1+s_1^2+s_2^2+\frac{(s_3+m s_1)^2}{1-m^2},
 \qquad r=\frac{\beta_3(s_3+m s_1)}{(1-m^2)C}.
\]
Using \(s_i^2=P/(f-P),f/(1-f),Q/(f-Q)\), respectively,
gives \(4.785<C<4.793,\ 1.36<r<1.37,\ t_3<.902\).
Projection of \(n_3\) off all normals at \(q\) except
\(n_4\) gives \(r q-(\sqrt{7/4}/2)U'_1\), timelike
and feasible. Therefore the segment from \(q\) includes
the point \((q-.48U'_1)/\sqrt{1-.48^2}\).

We have \(V\cdot U_3=Ct_3\). Uncentering \(U'_1\)
globally gives \(1/\sqrt{7/8}\) at coordinate 4 and
\(1/(8\sqrt{7/8})\) on the first three. Thus the new
point requires
\[
 (C-\sqrt{1-.48^2})^2\le
 \tfrac12\left(C^2-1+\tfrac38 C^2t_3^2+
 \frac{2C(.48)t_3\sqrt{33/8}}{8\sqrt{7/8}}+
 .48^2\frac{1+3/64}{7/8}\right).
\]
The left side exceeds \(15.26\), the right is below
\(15.21\). This excludes the dotted alternative.

### The label eight

It remains to take \(b=\cos^2(\pi/8)\). Project \(p\) off
\(n_2,c_2,c_3\) and normalize to \(q=Cp-V\). The vertex \(q\)
retains \(n_4,\ldots,n_{10}\) and contains the pair \(I_2(8)\).
Write \(r=-q\cdot n_3\) again. Then
\[
 C^2=1+s_2^2/(1-b)+s_3^2,\qquad
 r=\frac{\beta_2s_2/(2(1-b))+\beta_3s_3}{C}.
\]
Substitution of \(f=1-1/(D_2 b)\) gives
\(5.020<C<5.026,\ 2<r<2.1,\ 1.72<\beta_3<1.73,\ t_3^2<.924\).
As before \(V\cdot U_3=Ct_3\). Hence
\[
 F(q)\ge C-\sqrt{(C^2-1+3C^2t_3^2/8)/2}>.96,\qquad
 \sum_{a=1}^3 x_a^2\ge
 \frac{(C-1)^2}{C^2-1+3C^2t_3^2/8}>.49 .
\]
Both lower estimates use \(C=5.020,\ t_3^2=.924\)
by monotonicity. In particular \(x_4^2+x_5^2<.010\).
The projection of \(x\) onto the first two duals of
the new chain has norm at most
\((.1+\sqrt3/8)/\sqrt{3/4}<.366\). Indeed subtract the
mean on the last eight coordinates, then uncenter on
their first two. The first alone gives
\(X'_1\le(.1+\sqrt{1.5}/8)/\sqrt{7/8}<.271\).

For clarity first take the case of no contact to the retained
chain, so \(q\) has components \(I_2(8), A_1=\{c_3\}, A_7\).
For a feasible point in these directions we require
\(F(q)\le\sqrt{1-\rho^2}+\rho x\cdot U\) as in (1).
Thus \(t'_1<.62,\ t'_2<.74\), and the opposites
must tie by (3) of the projection notes, since a
distinct bond would give \(F(q)\le.457+.366\).
Write the common opposite \(d=s'q-V'\). It is orthogonal
to \(I_2(8)\), which has no connected spherical extension.
In particular \(d\ne n_3\). Put \(\gamma=-d\cdot c_3\).
Pairing with \(n_3\) gives
\[
     s'\left(r-\frac{\sqrt{7/4}}{2t'_1}\right)\ge\gamma\beta_3 .
\]
Indeed the \(A_7\) tangent part of \(n_3\), with the sign
convention above, is \(\sqrt{7/4}\,U'_1/2\). Also
\(s'\le .62\sqrt{1-\gamma^2}/\sqrt{1-.62^2}\) by the
retained cost at 1. For \(\gamma\ge.5\) the left side
is below .71 and the right exceeds .86. Thus \(\gamma=0\).

Two native contacts require one heavy by the affine
cycle obstruction. Then \(|V'|^2>1.48\) from the minimum
diagonal \(7/4\) and minimum off-diagonal \(1/4\) of the
inverse chain. Deletion 1 retains cost at least \(3/7\).
It follows that \((t'_1)^2>.48/(.48+4/7)>.45\),
impossible. A single simple has norm squared at most one.
A heavy off 1 must be double at 2 or 7 by deletion 1.
At 2 it gives \(|V'|^2=1.5\) with retained cost \(6/7\),
and at 7 the norm test fails. A lone weight \(a\) at 1
must exceed \(1/\sqrt2\). Six is affine, and for labels
at least seven,
\((t'_2)^2=(1-1/(1.75a^2))/(3/7)>.68\), impossible.
This leaves five, but the negative product with \(n_3\)
is then \(r\sqrt{1.75w-1}-7\sqrt w/8\in(.05,.1)\).

### A retained contact at label eight

By the inverse diagonals of the \(A_7\), formula (18) permits
only the following retained costs. The intervals use the same
\(1.72<\beta_3<1.73\) as before.

| \(j\) | \(\delta\) | \(q_0\) | respective bounds on \(a_3\) |
|---|---|---|---|
| \(4,10\) | \(1/2\) | \(7/16\) | \((.85,.86),(1.227,1.236)\) |
| \(5,9\) | \(1/2\) | \(3/4\) | \((.48,.50),(.73,.75)\) |
| \(6,8\) | \(1/2\) | \(15/16\) | \((.11,.13),(.24,.25)\) |
| \(4,10\) | \(1/\sqrt2\) | \(7/8\) | \((-.012,0),(.51,.53)\) |

Only a simple contact to \(n_{10}\) survives. The new
component at \(q\) is then an \(A_8\), ordered starting at
\(n_4\) and ending in the actual third wall. The normalized
projection \(c_3\) is its last unit dual. The first two unit
duals in this \(A_8\) have respective products
\(1/8,1/\sqrt{28}\) with \(c_3\), by the inverse Gram.
The projection of each onto the retained \(A_7\) points
along its corresponding old dual. Thus every unit vector
in their positive cone has component along \(c_3\) at
most \(1/\sqrt{28}\). Indeed the smaller product is the
larger times their correlation. Also \(|F(c_3)|<F(q)\le1\)
by timelikeness. Hence \(F\) on the first unit dual is
below \(.271+.125=.396\), and throughout the two-axis
unit cone it is below \(.366+1/\sqrt{28}<.556\).

The two opposites must still tie. Otherwise the comparison
at \(q\) gives \(F(q)\le.452+.893\cdot.556<.96\).
The two individual comparisons give \(t'_1<.76,\ t'_2<.90\).
The common opposite is orthogonal to \(I_2(8)\) and its
native norm squared exceeds one. For two contacts, one is
at 1 by deletion 1. At least one must be heavy. Thus the
norm squared is at least
\((16/9)(3/4)+2(2/9)/(2\sqrt2)>1.49\).
If the right contact is heavy, deleting 1 costs at least
\(7/8\), violating the first bound. If 1 is heavy and
the other is beyond 2, deletion 2 costs at least
\(1/2+3/7\), violating the second bound. For the two
contacts at 1 and 2 with 1 heavy, the norm squared exceeds
\(2.7\) directly and deletion 1 costs at least \(7/16\),
again impossible.

For one simple contact the norm test leaves only positions
4 and 5. These give an affine subset on the new wall and
a seven-node subchain centred at the contact. A heavy off 1
is double at 2 or 8 by deletion 1, giving an affine star
or failing the norm test. At 1 alone a weight \(a\) must
exceed \(1/\sqrt2\). Six is affine and nine or higher gives
\((t'_2)^2=(1-9/(16a^2))/(7/16)>.81\). For the remaining
labels the negative product against the original \(n_3\)
must be
\[
       r\sqrt{16a^2/9-1}-a(8+2a_3)/9 .
\]
The formula uses both ends of the new chain, since \(n_3\)
contacts \(n_4\) and the actual third wall. At five it is
negative. At seven and eight it is strictly between zero
and \(1/2\), using \(.90<a<.925\) there. This disposes
of all cases in which the third wall misses 1 and 2.

### A third opposite contacting the first two nodes

We continue under the same hypothesis on the first two walls,
so (17) and \(f>P\) still hold. Neither wall can close 3.
Indeed \(t_1^2>P\) forces \(\beta_1>1\), and even the
smallest remaining \(\beta_2\) in (17) fails deletion 3
since \(4\beta_2^2/3>1\).

At most one contact to nodes 1,2 is permitted by deletion
3. Say it is at \(j\) with weight \(u\). Again clear
\(n_4,\ldots,n_{10}\), writing \(q_0\) for the retained
cost there, zero if there is no contact. The new normalized
third wall has the form
\[
 c_3=t p-R U_3-L W_j,\quad
 L=\frac{2u}{\sqrt{3(1-q_0)}},\quad R=\sqrt{1+t^2-L^2}.
\]
Here \(W_j\) is the unit dual of the \(A_2\) on \(1,2\)
and \(t\) is a height. Deletion 3 requires
\(4u^2/3+q_0<1\). Hence
\[
 (u,q_0)\in\{(1/2,0),(1/\sqrt2,0),(\sqrt w,0),(1/2,7/16)\}.
\]
The last possibility uses a simple contact at \(k=4,10\).
The actual weight of the wall at 3 is
\[
 A=\sqrt{1-q_0}\,R/\sqrt{D_3}-ju/3-
 \begin{cases}0&q_0=0,\\(11-k)/16&q_0=7/16.\end{cases}    \tag{19}
\]
In particular \(1/\sqrt3\le L<1\).
The third axial point has squared cosine \(1+t^2/(1-L^2)\),
so \(t\le T=\sqrt{28.16(1-L^2)}\).
Write \(a=t_2=\sqrt f\). The first quadrilateral gives
\(a<.938\), since \(1+f/(1-f)+P/(f-P)<3.06^2\).

### Orthogonality still holds

Let \(K=\sqrt Q,\ B=\sqrt{1-Q},\ d_1=B/2,\ d_2=B\).
The product \(g=-c_2\cdot c_3\) satisfies
\[
       g\sqrt{1-f}=at-KR-d_j L .
\]
For \(g>1\), we have \(g/s_2<.18t-.196\) from \(a<.938\).
The previous common perpendicular then has cosine at least
\(t+1/(.18t-.196)>5.4\). For \(0<g<1\), again \(g\ge.5\).
The product equation gives
\[
 (.938-K)t>.5\sqrt{1-.938^2}+.184,
\]
so \(t>2.1\). Write \(z=L/\sqrt{1+t^2}<.431\). The spatial
correlation is \(k=K\sqrt{1-z^2}+d_j z\ge K\) in this range.
The corner bound (16) with this \(k\) requires
\(k\le(5.4^2-3)/(5.4^2+3)<.814\).
If \(t\le3.08\), then \(z>.178\) and the lower bound with
\(d_1\) exceeds .814 at both endpoints \(.178,.431\).
Thus \(t>3.08\). The same estimate as in the pure case gives
\(s_2>1.76,\ t<3.46\), since only \(k\ge K\) was used.
We must have
\[
       .5\sqrt{1-a^2}
       \le(a-K)t-.184-\frac{.256}{t+.1}.
\]
Indeed \(K(R-t)+d_j L\) increases with \(L\) for \(t>3.08\),
so use \(L=1/\sqrt3\) and rationalize the difference.
But \(s_2^2+t^2+s_2t\le21.12\) implies \(a<.911\) up
to \(t=3.23\) and \(a<.898\) thereafter. On the two intervals
use these respective bounds and the upper endpoint of \(t\)
on the right to obtain a contradiction. Thus \(g=0\).

### One scalar parameter for the last cases

Set \(m=-c_1\cdot c_3,\ H_1=3\sqrt P\,B/2,\ H_2=0\).
From \(g=0,\ t_1a=\sqrt P\) one obtains
\[
  a=K\sqrt{1+(1-L^2)/t^2}+d_j L/t,\qquad
  m=\frac{\sqrt P\,t(1-a^2)-aH_j L}{\sqrt{a^2-P}} .
                                                               \tag{20}
\]
Indeed \(U_1\cdot W_j-\sqrt P\,U_2\cdot W_j=H_j\),
and the spatial length of the first wall is
\(\sqrt{1+s_1^2}=a/\sqrt{a^2-P}\). The first expression
decreases with \(t\). The second numerator, even after
division by \(t\), increases strictly for \(0<a<1\).
Thus both \(m\) and \(m/t\) increase on \(m\ge0\).
The actual product magnitude is
\(m\sqrt{1-q_0}\).

For clarity the following endpoint bounds use just (20)
at \(T\), where the first term in \(a\) is
\(K\sqrt{1+1/28.16}>.7833\). They can be checked by
squaring, with \( .76980<K<.76981,\ .63828<B<.63829\)
and \(.67082<\sqrt P<.67083\).

* For \(u=\sqrt w\) and either \(j\) we get \(a>.940\).
  For \(j=2,\ u=1/\sqrt2\) we also get \(a>.940\).
* For \(q_0=7/16\), \(T<3.388\). At \(j=2\),
  \(a>.868,\ 0<m<.54\), contradicting the product gap
  after multiplication by \(3/4\). At \(j=1\),
  \(a>.855,\ m<.43\), so \(m=0\).
* For \(j=1,\ u=1/\sqrt2\), \(T<3.065\),
  \(a>.868,\ m<.12\), so again \(m=0\).
* For \(u=1/2,\ q_0=0\), \(T<4.334\).
  At \(j=1,2\) we have respectively \(a>.825,\ a>.868\).
  Both give \(m/t<.31,\ m<1.35\).

In the last line \(m>1\) is impossible. Project \(c_3\)
off \(c_1\) and normalize. As \(s_1>1\), this gives
\[
 C=\frac{t+m s_1}{\sqrt{m^2-1}}>
       \frac{1/.31+1}{\sqrt{1-1/1.35^2}}>5.4.
\]
Also \(1/\sqrt2\le m<1\)
requires \(t>3.2\) by (20) at \(3.2\) for each \(j\).
Then projection of \(p\) off the three walls gives
\[
    C^2=1+s_1^2+s_2^2+(t+m s_1)^2/(1-m^2)>5.4^2
\]
using \(s_1>1\). The null case \(m=1\) is excluded.

It remains to test \(m=0,1/2\). The intervals in the next
display are obtained by substituting their two endpoints
in (20), using the sign of the numerator at a zero.
The last column follows from (19).

| \(j\) | \(u\) | \(q_0\) | \(m\) | \(t\) | \(A\) |
|---|---|---|---|---|---|
| 1 | \(1/2\) | \(7/16\) | 0 | \((2.78,2.81)\) | \((.40,.44)\) or \((.78,.807)\) |
| 1 | \(1/\sqrt2\) | 0 | 0 | \((2.90,2.91)\) | \((1.17,1.185)\) |
| 1 | \(1/2\) | 0 | 0 | \((2.34,2.41)\) | \((1.01,1.06)\) |
| 2 | \(1/2\) | 0 | \(1/2\) | \((3.015,3.035)\) | \((1.16,1.173)\) |
| 1 | \(1/2\) | 0 | \(1/2\) | \((3.16,3.19)\) | \((1.39,1.414)\) |

The first line fails the label test. For line three
take the feasible timelike \(n_3+A c_3\). It requires
**four coordinates** after uncentering because of \(n_3\).
At \(u=.5\) write
\[
 \begin{split}
 t(A)&=\sqrt{D_3(A+j/6)^2-2/3},\\
 W_j(A)^2&=j(A^2+A/2)^2+(2-j)A^4+(A^2-1/2)^2+1/4 .
 \end{split}
\]
The four-coordinate inequality is
\(A t(A)-\sqrt{A^2-1}\le W_j(A)\). It fails for
\(j=1,\ 1<A\le1.06\).
Indeed the left minus right is decreasing and exceeds
.05 at the upper endpoint. For the derivative,
\(t+At'\) is below \(4.9\), \(A/\sqrt{A^2-1}\) exceeds
3, and \(W_1'\) exceeds \(3\) by convexity of
the norm of the positive convex entries and substitution at 1.

For the second line instead project \(p\) off the three
mutually perpendicular new normals to obtain \(q=Cp-V\).
At \(q\) their three singletons are detached from \(A_7\).
Put \(r_i=-q\cdot n_i\). From the norms and products of
the three old normals at \(q\),
\[
   r_1r_2=r_2r_3=.5,\qquad r_1 r_3=A/\sqrt2,\qquad
   r_3^2=A^2-9/16 .
\]
Indeed \(n_1\) contacts \(c_1,c_3\), \(n_2\) contacts
only \(c_2\), and \(n_3\) contacts \(c_3,n_4\). Thus
\(1.182<A<1.183,\ .914<r_3<.916\).
Also
\[
 C=At/r_3,\quad Z=V\cdot U_3=
 C(t-\sqrt{D_1/2}\,t_1)/(A\sqrt{D_3}),\quad
 t_1^2=1-1/(D_1(r_1^2+1/2)).
\]
Consequently \(3.74<C<3.77,\ Z<3.34\).

At the first \(A_7\) position let the opposite have height
\(s'\), tangent \(\tau\), weights \(\gamma_i\) at the three
singletons and cost \(Q'\) on the retained \(A_6\). Then
\(s'^2=(1-Q'-\sum\gamma_i^2)\tau^2/(1-\tau^2)\).
We must have \(\tau<.85\). Otherwise use the point at
tangent .85 on this axis. It requires
\[
 C-\sqrt{1-.85^2}\le
 \sqrt{\tfrac12(C^2-1+3 Z^2/8+
       2(.85) Z\sqrt{33/8}/\sqrt{56}+.85^2(67/56))}
 \ <3.16 ,
\]
impossible. The negative product with the old \(n_3\)
is \(s'(r_3-\sqrt{7/4}/(2\tau))-A\gamma_3\).
These are different walls since \(A>1\).
As \(s'<1.62\), the product gap requires both
\(\gamma_3=0\) and \(\tau=\sqrt{7/4}/(2r_3)\).
Now the negative product with \(n_2\) is
\[
      L\sqrt{1-Q'-\gamma_1^2-\gamma_2^2}-\beta_2\gamma_2,
      \qquad
      L=\frac{\sqrt{7/4}}{4r_3\sqrt{A^2-1}} .
\]
Here \(.57<L<.576,\ \beta_2^2=1+r_2^2>1\).
A positive \(\gamma_2\) makes this expression negative.
At \(\gamma_2=0\) the result lies either in \((.5,1/\sqrt2)\)
or in \((0,.5)\), since each positive cost is at least \(1/4\).
This leaves the last two lines of the table.

For both, project \(p\) off \(c_1,c_2,c_3\) to obtain
\(q=Cp-V\) with a detached \(A_7\). As \(n_3\) contacts
only \(c_3,n_4\) at \(q\), the norm identity there gives
\[
 r^2=(-q\cdot n_3)^2=\frac{4A^2}3-\frac9{16},\qquad
 C^2=1+s_1^2+s_2^2+\frac43(t+s_1/2)^2 .
\]
Projecting \(n_3\) off the other incident walls gives
the first \(A_7\) displacement at least
\(\sqrt{7/4}/(2r)\). Write \(S=\sqrt{C^2-1}\).
Resolving \(U_3\) along \(U_1\) gives
\(V\cdot U_3/S\le \sigma\) using
\(V\cdot U_1/S=C\sqrt P/(Sa)\), \(K_{13}<.5164\).
The two intervals for \(t\) give \(4.9<C\le5.4\) and
the following admissible displacements \(\rho\) and bounds.

| \(j\) | \(a\) | lower \(V\cdot U_1/S\) | \(\sigma\) | \(\rho\) |
|---|---|---|---|---|
| 2 | \((.918,.920)\) | .741 | .96 | .58 |
| 1 | \((.852,.854)\) | .799 | .93 | .45 |

The moved comparison on the first \(A_7\) direction requires
\[
 (C-\sqrt{1-\rho^2})^2\le
 \tfrac12\left((1+3\sigma^2/8)S^2+
 \frac{2\sigma S\rho\sqrt{33/8}}{8\sqrt{7/8}}+
 \rho^2\frac{1+3/64}{7/8}\right).
\]
At \(C=4.9\) the left side exceeds the right by more
than .1 for both lines. The left derivative exceeds 8
and the right derivative is below 7.5 throughout.
This finishes the proposed claim.

## Excluding all pure first ties of label seven or higher in \(A_{10}\)

**Proposed claim.** Keep the light-end orientation above.
Suppose the first two opposites coincide and their common
wall \(c\) has just one contact, at node 1. It has label five.
The proof does not require the marked-wall or heavy-face price.

Suppose \(c=\sqrt{D_1 b-1}\,p-\sqrt b\,\omega_1\).
Deleting 2 gives \(b<1\), and the norm test gives
\(b>11/20\). Six is affine, so assume the label is at
least seven. Use \(K=\sqrt{16/27},\ B=\sqrt{11/27}\)
as above. On the second axis we have
\[
  f=t_2^2=(20-11/b)/9,\qquad h=f/(1-f),\qquad
  q=\sqrt{1+h}\,p-\sqrt h\,U_2 .
\]
Here \(q\) has components \(H=I_2(m)=(n_1,c)\) and
\(T=A_8=(n_3,\ldots,n_{10})\). Every wall closing
an axis of \(T\) at \(q\) is orthogonal to \(H\), which
has no spherical extension.

In fact \(\sqrt{1+h}<3.06\). The moved comparison (2)
above applies if the first three directions of \(T\) are
not all tied, and also for a tie from a double and a simple
contact. With no exterior contact, the only other possibility
is a pure five at the first node of \(T\). Its height squared
is \(16w/9-1\), with \(w=\cos^2(\pi/5)\), and its negative
product with \(n_2\) is
\[
        \sqrt{(16w/9-1)h/D_2}-8\sqrt w/9 .
\]
This is below .5 since \(\sqrt{1+h}\le29/7\) by the
two-coordinate cap. Equality to zero would require
\(10.30<h<10.38\), between the values at labels 11 and
12. Thus the moved bound holds. Since \(h>8.4\) already
at label eleven it suffices to consider seven through ten.

### A corner on the perpendicular face

The third wall is distinct since \(4b/3>1\).
The polygon releasing 2 and 3 is a quadrilateral. Indeed
the [polygon inequality](compact_wall_prices.md#radius-and-polygon-corners)
with \(z\ge\sqrt{5/16},\ r=\sqrt{(1+K)/(1-K)}\)
excludes five sides since
\(2\arctan(zr)+\arctan(z/r)+2\arctan z>\pi\).
Thus the actual third wall \(d\) meets the first axis
of \(T\) at \(q\), and \(d\perp H\).

Write \(u=-d\cdot n_2\), and let \(q_0\) be its retained
cost on \(n_4,\ldots,n_{10}\). Clear those seven nodes
and normalize \(d\) to \(c_3=t p-RU_3-LW_2\), as in (19),
where \(L=2u/\sqrt{3(1-q_0)}\). We allow \(L=0\).
Since \(d\perp H\) and clearing the seven preserves
orthogonality, (20) now gives
\[
  \sqrt f=K\sqrt{1+(1-L^2)/t^2}+BL/t,\qquad
  t=\frac{\sqrt f\, BL+
     K\sqrt{B^2 L^2+(f-K^2)(1-L^2)}}{f-K^2}.             \tag{21}
\]
Indeed the projection of \(c\) off \(n_1\) points along the
second axis. The new corner \(q'=Cp-V\) lies on \(H,d\)
and the retained seven old nodes. Projection of \(p\)
off \(H\) and \(c_3\) gives
\[
  C^2=1+h+t^2,\qquad V\cdot U_2=C\sqrt f,\qquad
  Z=V\cdot U_3=C(K\sqrt f+B\sqrt{1-f-C^{-2}}).
                                                               \tag{22}
\]
The last sign follows from the positive coefficient of \(U_3\).
The two old normals \(n_2,n_3\) will again impose conditions
at this corner. The projection of \(n_2\) off \(H\) has square
\(-\sigma^2\), where \(\sigma^2=1/(4(1-b))-1\).
Since \(c_3\) is the remaining perpendicular to the seven
old nodes in \(H^\perp\cap(q')^\perp\), we have
\[
       -q'\cdot n_2=\sqrt{\sigma^2+u^2/(1-q_0)}.
                                                               \tag{23}
\]

### Restricting the third contact

At \(L=0\) put \(a_*=\sqrt{(1+t^2)/D_3}\), the effective
weight at 3. Formula (21) gives the following bounds.

| label | \(7\) | \(8\) | \(9\) | \(10\) |
|---|---|---|---|---|
| \(a_*\) | \((1.149,1.153)\) | \((.956,.958)\) | \((.884,.887)\) | \((.845,.850)\) |

The actual \(A=-d\cdot n_3\) follows from (18).
For a simple contact to 4 or 10 it is
\(.75a_*-7/16\) or \(.75a_*-1/16\). At 4 the result
is strictly between zero and .5, at 10 it lies between
.5 and \(1/\sqrt2\) or between that and \(\cos(\pi/5)\).
At 5 or 9 the possibilities are \(.5a_*-3/8,\ .5a_*-1/8\),
both in \((0,.5)\). At 6 or 8 use \(.25a_*-5/16\)
or \(.25a_*-3/16\), negative or in \((0,.5)\).
A double at 4 or 10 gives a negative weight or one in
\((0,.5)\). These exhaust retained contacts. With no retained
contact only seven survives, by the label gaps.

For \(L>0\) the possibilities are those following (19).
The upper bound \(t\le\sqrt{28.16(1-L^2)}\) in (21)
gives \(\sqrt f>.95\) for \(u\ge1/\sqrt2\), impossible.
With \(u=.5\) and \(q_0=7/16\) it gives \(\sqrt f>.928\),
leaving label ten. With \(u=.5,\ q_0=0\) it gives
\(\sqrt f>.868\), leaving labels eight to ten. In these last
three cases (21) and (19) give

| label | \(t\) | \(A\) |
|---|---|---|
| 8 | \((3.66,3.68)\) | \((1.46,1.48)\) |
| 9 | \((3.07,3.11)\) | \((1.18,1.207)\) |
| 10 | \((2.79,2.82)\) | \((1.05,1.08)\) |

For ten the four-coordinate test with \(W_2\) above
applies directly to \(n_3+A d\).
For the above tables one may use
\(.81174<b_7<.81175,\ b_8=(2+\sqrt2)/4,\)
\(.88302<b_9<.88303,\ b_{10}=(5+\sqrt5)/8\),
where \(b_i=\cos^2(\pi/i)\) in this paragraph. The bound
for nine follows by the triple angle formula.

### The three detached cases

We now have either label seven with \(u=0\), or label
eight or nine with \(u=.5\), and in each case \(q_0=0\).
The components at \(q'\) are \(H,\{d\},A_7\).
Write \(L_0=\sqrt{7/4}/2,\ r_i=-q'\cdot n_i\).
We have \(r_2=\sqrt{\sigma^2+u^2}\) by (23) and
\(r_3=\sqrt{A^2-1+L_0^2}\) by the projection of \(n_3\)
onto \(d,A_7\). At label seven also \(r_3=1/(2\sigma)\)
since the projection of \(n_2\) off \(H\) is \(\sigma q'\).

Let \(d'=s q'-V'\) close the first axis in this \(A_7\),
with axial tangent \(\tau\). Write \(\gamma=-d'\cdot d\)
and \(Q'\) for the cost on \(n_5,\ldots,n_{10}\).
Then \(d'\perp H\), and \(d'\ne n_3\) since \(A>1\).
The negative products with \(n_3,n_2\) are respectively
\[
    g=s(r_3-L_0/\tau)-A\gamma,\qquad
    g'=s r_2-u\gamma,\qquad
    s^2=(1-Q'-\gamma^2)\frac{\tau^2}{1-\tau^2}.            \tag{24}
\]
The actual first axis in the detached chain gives
\[
 C-\sqrt{1-\tau^2}\le
 \sqrt{\tfrac12(C^2-1+3Z^2/8+
               2\tau Z\sqrt{33/8}/(8\sqrt{7/8})+
               \tau^2(1+3/64)/(7/8))}.                   \tag{25}
\]
This uses the original \(x\) just as in the three-axis
comparison above.

At label seven \(2.88<C<2.89,\ Z<2.64,\ r_3<.874\).
The right side of (25) is below \(2.52\) even at \(\tau=1\).
If \(g\) or \(\gamma\) is positive, then
\(s(r_3-L_0/\tau)\ge.5\), so \(s>2.34\).
For \(Q'+\gamma^2\ge1/4\) this gives
\(\sqrt{1-\tau^2}<.348\), impossible. For \(Q'=\gamma=0\)
use \(s r_3-L_0\sqrt{1+s^2}\ge.5\), which requires \(s>2.60\).
This too contradicts (25) since \(1/\sqrt{1+2.60^2}<.360\).

At label eight \(4.26<C<4.29,\ Z<.937C,\ r_3<1.277\).
The comparison (25) already fails at \(\tau=.76\), and
larger \(\tau\) are excluded by the derivative argument in
(1). Thus \(s<1.17\) and
\(s(r_3-L_0/\tau)<1.17(1.277-.661/.76)<.5\).
At label nine we have
\[
    r_2^2=1/(4(1-b))-.75,\qquad
    r_2 r_3=(1+A)/2 .
\]
The second identity uses the product of the two old
normals at \(q'\). In particular \(1.196<A<1.1975\)
by substitution into \(r_2^2(A^2-9/16)=(1+A)^2/4\).
Also \(3.96<C<3.98,\ Z<3.63,\ r_3<.935\).
At \(\tau=.8\) the right side of (25) is below 3.34,
less than \(C-.6\), so \(\tau<.8\). Thus
\(s<4/3\) and \(s(r_3-L_0/\tau)<.15\).
In all three cases \(g=\gamma=0\).

Now (24) forces
\[
       (g')^2=\frac{r_2^2 L_0^2}{r_3^2-L_0^2}(1-Q').
\]
The coefficient lies in \((.440,.445)\) at seven and
\((.35,.38)\) at eight. For seven this uses the expression
\(7\sigma^4/(4-7\sigma^2)\), and for eight it follows from
\(1.46<A<1.48\). By the inverse of the remaining \(A_6\),
\(Q'\) is zero, \(3/7,5/7\) or \(6/7\).
At seven and \(Q'=3/7\) the result is strictly between
\(1/4\) and \(1/2\). The same holds with \(Q'=0\) in
the first two cases. Their other results are strictly
between zero and \(1/4\), finishing both exclusions.

At nine the coefficient is in \((1.39,1.412)\). Its
products with \(1-Q'=4/7,2/7,1/7\) are respectively
between \(3/4\) and \(\cos^2(\pi/7)\), between \(1/4\)
and \(1/2\), and below \(1/4\). This leaves \(Q'=0\),
so \(d'\) has only the first \(A_7\) contact. Move once
more, to the endpoint at that first position, writing
\[
  q''=(q'-\tau U'_1)/\sqrt{1-\tau^2}=C'p-V',
       \qquad .708<\tau=L_0/r_3<.712 .
\]
Now \(C'>5.59\), \(s=\tau/\sqrt{1-\tau^2}<1.02\),
and the remaining \(A_6\) is detached. The old \(n_4\)
has height \(s/\sqrt{7/4}\) at \(q''\) and contact .5
at the first \(A_6\) position. Its projection off the
other incident normals gives a feasible tangent
\(\sqrt{12/7}\sqrt{7/4}/(2s)>.8\) along that axis.
This ratio is below one since \(s>1\).

To check the resulting comparison uncenter on the first
five coordinates. The first three coefficients of
\(V'+.8U''_1\), for this new first dual \(U''_1\) of \(A_6\),
have norm at most
\[
   \frac{\sqrt{C^2-1+3 Z^2/8}}{\sqrt{1-\tau^2}}
      +\sqrt3(s/\sqrt{56}+.8/\sqrt{42})<6.82.
\]
The fourth is \(8s/\sqrt{56}+.8/\sqrt{42}<1.22\)
and the fifth \(5.6/\sqrt{42}<.865\). Consequently
\(C'-.6\le\sqrt{(6.82^2+1.22^2+.865^2)/2}<4.94\),
a contradiction. This excludes the nine as well.

### The attached case at label ten

Finally \(u=.5,\ q_0=7/16\). Here \(L=K\), hence
\(t=2\sqrt f\, BK/(f-K^2)\) and \(R=B(f+K^2)/(f-K^2)\).
By (19) the weight at 3 in case of contact to 10 is
\[
             A=\frac{30K^2-8f}{48(f-K^2)}=\cos(\pi/5).
\]
Contact to 4 subtracts another \(3/8\), impossible.
The new chain at \(q'\) is therefore \(A_8\) with
\(d\) appended to the right. By (22),
\(4.30<C<4.33,\ Z<.898C\).
The old \(n_3\) is perpendicular to \(H\) and contacts
the ends of this chain with weights \(1/2,A\). Hence
\[
    r_3^2=(16/9)(1/4+A^2)+2A/9-1,\qquad
    -n_3\cdot U''_1=(8+2A)/12
\]
for its first unit dual. The ratio of the latter to \(r_3\)
is between .90 and 1. As before project \(n_3\) off the
other incident walls to obtain the feasible displacement
\(.89 U''_1\). The component of \(U''_1\) along \(c_3\)
is \(1/8\), with the remainder along the first retained
unit dual of the \(A_7\). Thus (25) holds at \(\tau=.89\)
with an extra \(.89/8\) on the right since \(F(c_3)<1\).
Its left side exceeds \(3.84\) and the right is below
\(3.75\). This proves the claim for every single-contact
first tie.

### Two-contact ties reduce to the same computation

In fact the only possible first tie is the pure terminal five.
To see this, deleting 1 permits at most one contact on
\(2,\ldots,10\). The inverse of this \(A_9\) permits only
a simple at \(2,3,9,10\) or a double at \(2,10\).
A lone simple cannot give the required indefinite diagram.
A lone double at 2 makes the affine star, while at 10 its
norm is too small. Thus there is a contact at 1.

For two contacts at least one is heavy by the affine cycle
obstruction. A double at 10 fails deletion 2. A double
at 2 gives retained cost .9 on deleting 1 and height
squared at least
\(D_1/4+D_2/2+C_{12}/\sqrt2-1>2.2\).
But \(h_1\le H(.55)<11\) by the first coordinate.
A simple at 9 fails deletion 2 with a heavy at 1.
With a simple at 3 or 10, deletion 2 permits only a
double at 1, giving retained cost \(1/2+4/9\).
At 3 this gives \(h_2>30\), and at 10 the path
\(n_{10},c,n_1,n_2,n_3\) is affine.

We are left with a simple at 2 and a heavy
\(\beta=\cos(\pi/m)\) at 1. Put \(b=(1+\beta)/2\).
The same \(f,h,\sigma\) as above apply with this \(b\),
which corresponds to the **doubled label** \(2m\).
Indeed clearing \(n_1\) gives
\[
      1-f=\frac{4(1-\beta)}{D_2(1+\beta)},\qquad
      \sigma^2=\frac{1}{2(1-\beta)}-1 .
\]
Labels \(m\ge8\) violate \(\sqrt{1+h}\le29/7\).
For \(m=6,7\) the same detached moved comparison on
\(I_2(m)+A_8\) gives \(\sqrt{1+h}<3.06\), impossible,
since neither dihedral admits a spherical extension.
The exceptional pure five in that comparison would still
require \(10.30<h<10.38\), whereas \(h>10.38\) already
at doubled label twelve.

For \(m=4,5\) the polygon on 2 and 3 is again a
quadrilateral, since the cycle on \(c,n_1,n_2\) prevents
a tie with 3. Let \(v=-d\cdot n_1,\ l=-d\cdot c\).
The projected negative product after clearing the old
normals except 2,3 is
\[
         G=\frac{l+\beta v}
          {\sqrt{(1-\beta^2)(1-v^2-q_0)}} .
\]
If positive it is at least \(1/\sqrt3\). At the
intersection the squared cosine is at most \(5.4^2\),
so (16) with \(K=\sqrt{16/27}\) requires \(G<.59\).
This forces \(m=4,\ v=1/2,\ l=q_0=0\).
Here the projected heights \(s,t\) have \(3.76<s^2<3.78\)
and \(st\ge(K+G)/(1-K)>5.85\). Therefore
\(s^2+t^2+2Gst>19\), contradicting
\((1-G^2)(5.4^2-1)<18.78\). Thus \(d\perp H\).

For \(m=4,5\) this is exactly the preceding argument
at doubled labels eight and ten up to (24). Only the
detached case at doubled label eight requires care,
since \(d'\) might contact \(H=I_2(4)\). The equation
for \(g\) still holds, and an extra cost in \(s^2\)
can only decrease the bound on \(s\). Thus \(g=\gamma=0\).
A contact to \(H\) would have weight \(1/2\), contributing
\(1/(4(1-\beta^2))=1/2\) to the retained cost.
Now \(s\le L_0/\sqrt{2(A^2-1)}<.45\), but \(g'\)
is \(s r_2-1/(4(1-\beta))<0\). Hence there is no such
contact and (24) applies unchanged.

## Where a terminal five defeats the prefix comparisons

Here is a limitation of the method, in the same connected
\(A_{10}\) at cap one. Even keeping **all** feasible positive
combinations of the old walls, the terminal five and the next
actual opposite does not suffice. In fact the section releasing
1 through 5 can be a compact prism with all ten of its vertices
strictly within the farthest bound except the marked vertex.
The following example is an **unbounded** chamber. It does not
give a compact polytope or satisfy the requirement to close the
remaining five axes. It isolates the need for additional walls.

Keep \(p,n_i\) and the same \(A_{10}\) coordinates. Use two
additional unit walls
\[
 c=s p-\sqrt w\,\omega_1,\qquad
 d=S p-\tfrac12\omega_4-\beta\omega_5,\qquad
 s^2=20w/11-1,\quad S^2=(3+48\beta+60\beta^2)/11.
\]
Take the positive root of
\[
     (20w-11)(3+48\beta+60\beta^2)=w(7+12\beta)^2.
\]
This makes \(c\perp d\), with \(1.077<\beta<1.078\),
\(3.361<S<3.364\). All other products follow from the
specified weights. In particular \(d,n_5\) are dotted.
The test vector, in units of \(1/1000\), is
\[
      x=(336,330,324,318,200,-176,-180,-184,-188,-192,-588).
\]
It has sum zero, squared norm .98308 and light five-coordinate
sum of squares .467896. The interior test \(0<F(f)<.55\)
holds for each of the twelve unit walls. In particular
\(0<F(c)<.053,\ 0<F(d)<.145,\ F(n_5)<.213\).

### The compact section

The two minimal nonspherical sets are
\(L=\{c,n_1,n_2,n_3,n_4\}\) and \(M=\{d,n_5\}\).
Indeed deleting one node from each leaves a spherical diagram.
On the side of \(c\) one gets an initial segment through at
most \(H_4\), with the rest a union of simple paths. Thus
each of these ten deletions gives a finite vertex by projection
of \(p\). In the section holding \(n_6,\ldots,n_{10}\) there
are seven inequalities, with the pairs of incompatible sets
as above. To see directly that the section is compact, write
the displacement \(y\) in the cone of \(U_1,\ldots,U_5\).
The inequality from \(c\) bounds this cone since all five
products are positive. In fact \(c\) only furnishes the
first four cuts. For \(d\), deletion 5 leaves cost \(2/5\).
On each other axis the \(c\)-cut is first, as follows also
from the actual vertices just constructed. In a vertex of
the bounded Euclidean section at most two cone coefficients
are nonzero. If exactly two are nonzero both inequalities
are active, so one index must be 5 and the other in 1 through 4,
by the strict ordering of the two cuts on each axis. This
accounts for the ten vertices, all strictly inside the Klein ball.

Here are direct estimates for \(F\) there. With only direction
\(j\in\{1,2,3,4\}\) released, the projection of \(c\) clearing
the retained normals has squared length
\(a=1-2(j-1)w/j\). Its spatial part uncenters to the
constant \(\sqrt{2w}/j\) on the first \(j\) coordinates.
The same holds when additionally releasing 5.
For \(d\), releasing 5 and possibly \(j\), the analogous
squared length \(b\) is at least \(3/5\), since the retained
cost is at most the deletion-5 cost. Its spatial part uncenters
to a decreasing vector on the first five with mean
\(\sqrt2(\beta+.4)\), by averaging the last \(5-j\) entries
of the original five when \(j\) is released. The two
projections remain orthogonal since the retained supports
are separated by \(j\).

Set \(h=s^2/a,\ k=S^2/b\), putting an absent term equal
to zero. The projection of \(p\) off the active normals,
after normalization to a vertex, therefore has
\[
    F\le \frac{1+.145h+.09k}{\sqrt{1+h+k}}\le1.
\]
Indeed the two relative bounds on the unnormalized wall
distances are \((s-.327\sqrt{2w})/s<.145\) and
\((S-1.508\sqrt2(\beta+.4))/S<.09\), respectively.
Here \(h<11,\ k<19\), so the final inequality is strict
except at \(p\). Thus the entire compact section passes
the comparison by convexity on geodesics.

### All positive combinations, including the Schur tests

Let \(\mathcal K\) be the nonnegative cone generated by
the twelve normals. It includes \(p\), since
\(sp=c+\sqrt w\,\omega_1\).
Let \(\mathcal P\) be the homogeneous cone of points with
nonpositive products on all twelve walls. We claim
\[
           F(Y)\le\sqrt{-Y^2}\quad(Y\in\mathcal K\cap\mathcal P).
                                                               \tag{26}
\]
Every nonzero such \(Y\) is timelike. Indeed its nonnegative
representation implies \(Y^2\le0\). If null, all generators
used would be perpendicular to \(Y\), so their Gram matrix
would be positive semidefinite and singular. This is impossible
as every subset either contains \(L\) or \(M\), or is spherical.
The time orientation follows from \(F(Y)>0\).
By the reverse triangle inequality it suffices to prove (26)
on the extreme rays.

Represent such a ray with positive coefficients on a linearly
independent support. A tight inequality outside the support
annihilates its whole span by acuteness. Thus all but one of
the supporting normals must be tight, since otherwise one can
perturb within the support in both directions. These tight
normals are spherical, being perpendicular to a timelike vector.
Consequently the support contains exactly one of \(L,M\),
and the nontight generator lies in that set. Any separate
component of the support is impossible, since it would be
spherical and perpendicular to \(Y\) with positive coefficients.

For the following argument scale \(Y=p-V\). When writing
\(V\) in raw coordinates, replace each dual \(\omega_i\)
by the vector equal to \(\sqrt2\) on its first \(i\)
coordinates and zero elsewhere. Center to recover \(V\).
If a fixed total \(R\) of raw coefficients is spread evenly
on positions \(j+1,\ldots,m\), with all other coefficients
fixed, \(|V|^2\) is affine in \(1/(m-j)\).
Moreover \(x\cdot V\) is concave in this parameter for
\(R\ge0\). Indeed partial sums of the decreasing entries
are concave in the number of terms, and dividing by that
number gives their perspective as a function of its reciprocal.
Thus
\[
                 \sqrt{1-|V|^2}+x\cdot V\ge1             \tag{27}
\]
need only be checked at the two endpoint lengths.

If the support contains \(L\) and omits \(n_5\), the ray
is already in the compact section, as all later normals
would form a separate component. Otherwise it contains \(L\)
and omits \(d\), with consecutive old nodes up to \(n_{m-1}\).
The total of the raw coefficients is \(R=\sqrt{2w}/s\).
If the nontight wall is \(c\) they are constant on the first
\(m\) positions. If it is \(n_j\), they are constant
\(s/\sqrt{2w}+R/11\) through \(j\), by the contact with \(c\),
and the remaining positive raw sum is spread on \(j+1,\ldots,m\).
The endpoint lengths \(m=5,11\) both give points of the compact
section. Indeed the first case of length 5 is the same
projection with no normals past \(n_4\), and length 11 makes
the whole tail constant. In either case the point is obtained
by projecting the nontight wall off the rest of the indicated
support, so inverse positivity and acuteness verify all the
other inequalities.

Suppose instead the support contains \(M\). It cannot contain
\(c\), since the only path to it requires all of \(L\).
The old normals in the support are \(n_{j+1},\ldots,n_{m-1}\)
with \(0\le j\le4,\ 6\le m\le11\). Write
\[
   H=\sqrt2(\beta+1/2)/S,\qquad l=\sqrt2\beta/S,\qquad
   R=4H+l .
\]
Then \(.6629<H<.6641,\ .4527<l<.4537,\ 3.104<R<3.111\).
The raw vector of \(d/S\) with the spatial sign reversed
has entries \(H,H,H,H,l\), then zeros. The ray has this same
total and its first \(j\) entries unchanged.
If \(d\) is nontight the remaining sum is spread through \(m\).
If \(n_5\) is nontight there are \(5-j\) copies of
\[
             b_j=\frac{1+R^2/11-jH^2}{(4-j)H+l}
\]
followed by \(m-5\) copies of \(a_j/(m-5)\), where
\(a_j=R-jH-(5-j)b_j>0\). These formulas just solve
the tight old equalities and \(Y\cdot d=0\).
Again take the endpoints \(m=6,11\) in (27).
At 11 the tail is constant, so the projections are again
in the compact section.

At \(m=6,\ j=4\), the two rays are \(d+\beta n_5\)
and \(n_5+\beta d\). Both have \(F<.38\) and
\(\sqrt{-Y^2}=\sqrt{\beta^2-1}>.39\) at this scale.
For \(j\le3\) and \(d\) nontight, the raw coefficients
are decreasing on the first six. Hence
\(x\cdot V\ge1.408R/6>.72\), and
\[
            |V|^2\le 3H^2+(H+l)^2/3-R^2/11<.88
\]
by averaging from \(j=3\). For \(n_5\) nontight use
\(.49<b_j<.606,\ 0<a_j<.13\).
For example \(H-b_j=N/((4-j)H+l)\) with
\(N=4H^2+Hl-1-R^2/11>0\), and
\(a_j=l-H+(5-j)(H-b_j)\) increases with \(j\).
The squared norm is at most the larger of the values
at \(j=0,3\). Indeed it is convex in \(y=H-b_j\),
since \(U=(5-j)y=(N+(H-l)y)/H\) and the expression is
\[
          5H^2+U(y-2H)+(U+l-H)^2-R^2/11 .
\]
Using \(b_0<.606,\ b_3<.504\) gives \(|V|^2<.979\),
while
\(x\cdot V\ge.318R-.118 b_j-.418a_j>.86\).
This proves (27) and completes (26).

In particular all negative-square Schur comparisons from
these normals hold. All positive-square ones hold too, since
every spherical set extends to one of the ten vertices above.
The corresponding squared projection distance for a vertex
\(q\) is \(F(q)^2-1+|x|^2\le |x|^2\), and decreases upon
discarding normals. For the heavy pair and its \(H_3,H_4\)
extensions the distance is below .22 already on all of \(H_4\).
Indeed \(F(q_4)<.74\) at the fourth endpoint, and the
projection of \(x\) on the first four duals has squared norm
\(\sum_{i=1}^4 x_i^2+1.308^2/7<.674\).
Use \(F(q_4)^2-1+.674<.222\), or the sharper
\(F(q_4)<.735\) by substitution. Thus the heavy-face
prices through .595 are respected. This example explains
why continuing the proof at a terminal five requires
information beyond these walls.

### The same obstruction in \(A_9\)

The identical comparison in dimension nine has the following
data. Set \(N=10,\ s^2=1.8w-1,\ S^2=.2+4\beta+5\beta^2\).
Keep the same formulas for \(c,d\) using the new duals and take
the positive root of
\[
          (1.8w-1)(.2+4\beta+5\beta^2)=w(.6+\beta)^2.
\]
It has \(1.087<\beta<1.089,\ 3.233<S<3.239\).
Take
\[
     1000x=(328,322,316,310,188,-180,-215,-240,-279,-550).
\]
The sum is zero, the squared norm .959134 and its first five
cost .442568. The old distances are positive and below .27.
Also \(0<F(c)<.048,\ 0<F(d)<.087,\ F(n_5)<.261\).
The section holding \(n_6,\ldots,n_9\) again has the same
ten vertices. In its comparison use .319 for the early
mean and 1.464 for the first-five sum. The two relative
bounds remain below .145 and .09 with \(h<11,\ k<19\).

For the extreme-ray argument replace every centering
denominator 11 by 10 and take the last endpoint \(m=10\).
The sum left after the first \(j\le4\) raw coordinates
in the \(L\) case remains positive. For \(M\), the two rays
at \(j=4,m=6\) now have \(F<.38\) and length
\(\sqrt{\beta^2-1}>.42\). The constants in the other
comparisons satisfy
\[
 .6935<H<.6945,\quad .475<l<.476,\quad 3.249<R<3.254.
\]
Use that \(H\) decreases and \(l\) increases with \(\beta\).
At \(j\le3\), with \(d\) nontight, we have
\(x\cdot V\ge1.284R/6>.69,\ |V|^2<.85\).
With \(n_5\) nontight use \(b_0<.634,\ .519<b_3<.528\)
and \(0<a_j<.133\). The convexity estimate gives
\(|V|^2<.973\) while
\(x\cdot V\ge.310R-.122 b_j-.490a_j>.86\).
Thus (26) holds unchanged. For the heavy-face comparisons
use \(F(q_4)<.72,\ \sum_{i=1}^4 x_i^2+1.276^2/6<.68\).
Here four original axes are still unclosed.

## Large labels in the first tie of a connected \(A_9\)

There is a second hand reduction at cap one, again with the
first five coordinates light. A tie on 1,2 has the same
one-contact or two-contact form as in the \(A_{10}\) proof.
Write \(m_*\) for its label at 1, doubled in the two-contact
case. Then \(m_*\le9\). At nine, the third opposite has
just two remaining profiles as specified below.

Indeed after deleting 1 the remaining \(A_8\) permits simple
contacts only at \(2,3,8,9\), doubles only at \(2,9\).
The same cycle, affine and norm exclusions apply. In the
two-contact case a double at 2 now costs \(8/9\) with
squared height above 2, violating \(h_1\le H(5/9)\).
A double at 9 and a simple at 8 each fail deletion 2
with the required contact at 1. At 3 a simple with a
double at 1 gives retained cost \(15/16\) on deletion 2
and squared height above 1.9, violating \(h_2\le H(5/8)\).
At 9 the simple with double at 1 is again affine.

Consider \(m_*\ge9\), write \(b=\cos^2(\pi/m_*)\).
The second tangent satisfies \(f=t_2^2=(9-5/b)/4\).
At \(q\) on that axis the retained chain is \(A_7\).
For \(m_*\ge11\) the other component \(H\) admits no
connected spherical extension. Apply (2) with \(M=8\).
For a distinct bond among the first three positions the
two bounds there are already below 3.04 at \(C=3.04\)
and have derivative below one thereafter. The same holds
for the double and simple tie using \(\eta=.23\).
For the pure-five tie the product with \(n_2\) would be
\[
       \sqrt{(7w/4-1)h/3.2}-7\sqrt w/8,\qquad h=f/(1-f).
\]
This is below .5 by \(h\le160/9\) and could vanish only
at \(10.9<h<11.2\), between labels twelve and thirteen.
Thus \(1/\sqrt{1-f}<3.04\), impossible already at eleven.
For these last angle checks one can use \(3.14159<\pi<3.14160\)
and the cosine Taylor bounds through orders four and six.

### Why the 2,3 polygon still has four sides

The energy cap \(5/7\) gives cosine at most six on this
polygon. The projection of the common wall on its plane
is directed along \(U_2\) with height \(s=\sqrt h<2.9\).
Write \(t\) for the other projected height and \(G\) for
the projected negative product. Put \(K=\sqrt{7/12}\)
and \(B=\sqrt{5/12}\). For \(G>1\) the common perpendicular
would give
\[
     6\ge\frac{s+Gt}{\sqrt{G^2-1}},\qquad
     G/s\le t-K\sqrt{1+1/s^2}\sqrt{1+t^2}<a=.193t-.065.
\]
Here \(t<6\) by the first inequality. For \(t\le2.4\)
we have \(G<1.16\), impossible since
\((t+1/a)/\sqrt{1-1/G^2}>6\).
For \(t\ge2.4\) the polynomial
\[
      (1+ta)^2-36(a^2-1/2.9^2)
\]
is positive, again impossible. It is convex there by
two differentiations, its derivative changes sign between
3.5 and 3.7, and at 3.7 its value exceeds .6 with derivative
below .3. Thus the projected sides meet. The contact gap
and (16) give \(G<.657\). For \(H=I_2(5)\) the formula
in the two-contact reduction above excludes any contact
of \(d\) to \(H\), since
\(\cos(\pi/5)/\sqrt{3(1-w)}>.657\). For \(H=I_2(9),I_2(10)\)
there is no spherical extension. Hence \(d\perp H\).

### The third wall

Equations (21) and (22) hold with the new \(K,B,f\) and
\(D_3=4.2\). In (19) use right correction
\(\delta(10-k)/7\) at node \(k\) of weight \(\delta\).
For \(u=0\) the effective weight is
\(\sqrt{f/(4.2(f-K^2))}\) in \((.888,.892)\)
or \((.850,.854)\) for nine and ten. Both miss the label
spectrum. A retained simple at 4 or 9 gives this weight
times \(\sqrt{4/7}\) minus \(3/7\) or \(1/14\),
forbidden in either case. At 5 or 8 use
\(\sqrt{2/7}\) and \(5/14\) or \(1/7\).
At 6 or 7 use \(\sqrt{1/7}\) and \(2/7\) or \(3/14\).
For a double at 4 or 9 the multiplier is still
\(\sqrt{1/7}\) and the correction is \(6/(7\sqrt2)\)
or \(1/(7\sqrt2)\). All these weights are negative
or strictly between zero and .5.

For \(u>0\) the only possibilities \((u,q_0)\) are
\((1/2,0),(1/\sqrt2,0),(\sqrt w,0),(1/2,3/7)\).
The bound \(t\le\sqrt{35(1-L^2)}\) in (21) excludes
the five, and also the double for \(m_*=9\).
At \(m_*=10,\ q_0=0\), the two remaining possibilities give
\[
 \begin{array}{c|cc}
 u&t&A=-d\cdot n_3\\ \hline
 1/2 &(2.74,2.79)&(1.05,1.09)\\
 1/\sqrt2 &(3.35,3.38)&(1.18,1.203)
 \end{array}
\]
by substitution in (21) and (19).
For \(u=.5\) use the four-coordinate test with \(W_2\),
now with \(t(A)=\sqrt{4.2(A+1/3)^2-2/3}\).
It still fails at \(A=1.09\), by more than .01, and
the same derivative argument applies on \([1.05,1.09]\).
The other case is treated below with the nine.

With \(q_0=3/7\), \(L=K\) and \(R=B(f+K^2)/(f-K^2)\).
For a retained simple at 9 the weight at 3 equals
\[
       \frac{5(f+K^2)}{21(f-K^2)}-\frac{17}{42}
                      =\frac{1}{2(4b-3)}.
\]
This is exactly \(\cos(\pi/9)\) at nine by the triple
angle formula, and \(\cos(\pi/5)\) at ten. Moving the
retained contact to 4 subtracts \(5/14\), forbidden
in both cases.

At ten the new corner on \(H,d,n_4,\ldots,n_9\) has
\(4.23<C<4.26,\ Z<.892C\) by (22).
The new chain \(A_7\) has \(d\) at the right end.
The tangent of \(n_3\) contacts the two ends with
\(1/2,\sqrt w\), so
\[
     r_3^2=\tfrac74(1/4+w)+\sqrt w/4-1,\qquad
     -n_3\cdot U''_1=(7/8+\sqrt w/4)/\sqrt{7/4}.
\]
Their ratio \((-n_3\cdot U''_1)/r_3\) lies in
\((.91,1)\). As before the first displacement .91 is
feasible. Use the analogue of (25), including the
component \(1/7\) along the projected third wall. We need
\[
 C-\sqrt{1-.91^2}\le .91/7+
 \sqrt{\tfrac12(C^2-1+3Z^2/7+
       2(.91)Z\sqrt{30/7}/(7\sqrt{6/7})+
       .91^2(1+3/49)/(6/7))}.
\]
The left side exceeds 3.81 and the right is below 3.79,
excluding the attached ten. For the nine we still have
\(u=1/2\) with either \(q_0=0\) and \(A\) given by
(21),(19), or a simple at 9 and \(A=\cos(\pi/9)\).

## The remaining distinct pair at the light end

In either connected rank 9 or 10, write \(N=10,11\)
respectively. When the first two opposites are distinct
they are **orthogonal as actual walls**. If both touch
the retained chain \(T=(n_3,\ldots,n_{N-1})\), the first
touches at one of its last two nodes and the second at
one of its first two. The negative product after projection
and normalization can then be only
\[
      \begin{cases}
       1/9,\ 1/3 & N=10,\\
       1/10,\ 1/\sqrt{10} & N=11 .
      \end{cases}
\]
With just one retained contact it is zero. The earlier
\(A_{10}\) argument requires at least one such contact
in that rank. These reductions use the actual first
quadrilateral, without assuming a flag chamber.

Indeed if a retained contact occurs, the cost on \(T\)
is at least \(7/16\). An actual negative product would
therefore give a projected magnitude \(G\ge2/3\).
But the intersection in the first quadrilateral has
cosine at most \(13/3\), and (16) with \(K\ge2/3\)
requires \(G<.58\). With no retained contact the
orthogonality was proved at the start of the note.

To locate the first wall's possible retained contact,
delete 1 as in the tie calculations. A double at the far
end together with a simple at 1 gives an affine path,
and two doubles give an affine triple. At weight at
least five on 1 with this double, the squared height
exceeds \(1.29\) with retained cost at least \(8/9\),
violating \(h_1\le H(5/9)=11.25\).
For a simple contact at 3 the weight \(\gamma\) at 1
must be at least \(\cos(\pi/5)\), since a double at 1
would close 2 and two simple contacts are affine.
In rank ten even the five gives \(h_1>12\).
In rank nine any label at least six gives \(h_1>11.25\),
and for the five the shadow would require
\[
  t_2\ge\frac{\sqrt{3.2}(\gamma/2+7/16)}
       {\sqrt{1.8\gamma^2+1.4\gamma+.05}}>.978
       >\sqrt{T(5/8)}.
\]
Thus the only possible retained contact of the first
wall is simple at \(N-2\) or \(N-1\). In either case
the weight at 1 is at least a five by the affine path
through the double. Without a retained contact the
first wall has a dotted at 1 and possibly a simple at
2, since otherwise deletion 2 is spherical. A double
at 2 is ruled out by the first-axis cost or the affine
star as before.

Finally, write \(Q_i\) for the cost on \(T\) of the
contact of wall \(i\), with weight \(\delta_i\) and
local index \(j_i\). When both occur the projected magnitude is
\[
        G=\frac{\delta_1\delta_2
                  (C_T)_{j_1j_2}}{\sqrt{(1-Q_1)(1-Q_2)}} .
\]
The same inverse diagonal test and the second-axis
bound permit only an end or next-to-end contact, with
a double possible only at an end. Indeed at \(N=10\)
the third positions from each end cost \(15/16\).
This leaves no other contact except at 2, where
even a simple gives axial cosine at least
\(4\sqrt{3.2}(.5+3/16)>13/3\); a zero would
leave only a simple contact. At \(N=11\)
these positions already cost one.
Two contacts within the last two positions give \(G\ge2/3\),
so the second must be near the other end. Substitution of
\((C_T)_{ab}=2\min(a,b)(N-2-\max(a,b))/(N-2)\)
now gives the two stated values. The smaller is for two
simple end contacts. The larger is for one simple end
and one simple next-to-end or double end. With neither
contact a simple end, one has \(G\ge1\).

## Crossing the chain excludes the terminal five in \(A_{10}\)

**Proposed claim.** At a farthest vertex of connected type
\(A_{10}\), neither end can have a pure label-five opposite,
even at the full cap \(|x|^2<1\). In particular, with the light
end first, directions 1 and 2 are distinct, their opposites
are orthogonal, and at least one touches the retained chain.
The proof here needs no light orientation. It uses the actual
opposites on axes 5, 9 and 10. This is where the prefix example
above is insufficient.

Use the old notation \(C_{ij}=2i(11-j)/11\) for \(i\le j\),
\(D_i=C_{ii},\ X_i=x\cdot U_i\). Suppose
\[
 c=sp-a\omega_1,\qquad a=\cos(\pi/5),\quad w=a^2,\quad
 s=\sqrt{20w/11-1}.
\]
It closes directions 1 through 4. Put \(k_i=a C_{1i}/\sqrt{D_i}\).
The comparison used repeatedly below for an opposite
\(T p-v\) at \(i\), with retained cost \(q<1\), is
\[
   X_i\ \ge\ J\left(\frac{T}{\sqrt{T^2+1-q}}\right)
           =\frac{T}{\sqrt{T^2+1-q}+\sqrt{1-q}}.          \tag{28}
\]

For positive definite wall sets of types \(I_2(m)\) with
\(m\ge4\), \(H_3\) or \(H_4\), use the
[Coxeter-face comparison](compact_face_distances.md)
with \(b_8=.595,\ b_7=.535,\ b_6=.39\), respectively.
In particular for **any** vector \(W\) in their span,
\[
                  F(W)\le\sqrt{(1-b_i) W^2}              \tag{29}
\]
when the face has dimension \(i\). To check the two lower
dimensions, the [local rank prices](compact_marked_wall.md#inherited-inputs-and-scope)
hold at an ordinary farthest vertex in those dimensions with
the smaller exterior ranks permitted. For seven and two
components use \(.56,\ .09+.448,\ .298+.309\).
For three components one rank at least three suffices with
the pair price \(2-\sqrt3\). For four or more take
\((2-\sqrt3)/2\) on average. For six use \(.56\) alone,
then \(.448,\ .09+.309,\ 2(.298)\) for two components.
The stated \(b_6\) follows from these sums, the three-component bound
\(3(2-\sqrt3)/2\), and the same bound per component thereafter.

### The last opposite and a two-coordinate separation

Write \(e=Rp-v_e\) for the last opposite.
There are two special possibilities with \(-e\cdot c=1/2\):
\[
 \begin{array}{c|c|c|c}
    &v_e& \beta & R\\ \hline
  \mathrm{I}&\beta\omega_{10}&(1.414,1.415)&(1.623,1.625)\\
  \mathrm{II}&\beta\omega_{10}+\omega_9/2
             &(1.011,1.012)&(1.825,1.827)
 \end{array}                                             \tag{30}
\]
All other possibilities have \(X_{10}>.71\).
Here is the full verification.

Deletion 10 permits just one retained contact, simple at
1,2,8,9 or double at 1,9. There is a contact at 10 by
the norm and affine tests (a lone double at 9 makes an
affine star, and simple alone cannot make a Lannér diagram).
For the pure case and the simple at 9 write \(\epsilon=0,1\)
respectively. Then
\[
 R^2=(20\beta^2+\epsilon(18\beta-2))/11-(1-\epsilon),
 \qquad -e\cdot c=sR-2a(\beta+\epsilon)/11 .
\]
This product magnitude increases with \(\beta\) on the
positive-height branch. It is positive already at the
minimum permitted weights \(a,1/\sqrt2\), respectively.
Solving at \(1/2\) gives (30). At \(1/\sqrt2\) or higher,
case I has \(\beta>1.81\). If the contact with \(c\) is
finite, (29) applied to \(e+(-e\cdot c)c\) gives
\(F(e)<.45\), so \(X_{10}>(R-.45)/\sqrt{1+R^2}>.71\).
If dotted then \(\beta>2.4\) and (28) suffices. For case
II with product at least \(1/\sqrt2\), \(\beta>1.4\),
and (28) suffices with \(q=.45\).

For a simple at 1 the product with \(c\) requires
\[
       s\sqrt{(20\beta^2+2\beta-6)/11}\ge a(2\beta+10)/11 ,
\]
forcing \(\beta>1.65\), enough in (28) with \(q=.45\).
A double at 1 requires \(R\ge10\sqrt2\,a/(11s)\)
with \(q=.9\). A simple at 2 requires \(R\ge9a/(11s)\)
with \(q=.8\). For a simple at 8 use \(\beta\ge1/\sqrt2\)
by the cycle test, giving \(R^2>2,\ q=.8\).
For a double at 9 use \(\beta\ge1/2\) and
\(R^2>2,\ q=.9\). These all give \(X_{10}>.71\).

In (30) the three normals \(n_1,c,e\) form \(H_3\).
Projecting \(e\) off \(c,n_1\) and using positivity of
the distances gives
\[
         F(e)<\sqrt{.465(1-1/(4(1-w)))}<.359 .
\]
Thus case I has \(X_{10}>.662\). In case II one can
also clear \(n_9\) from \(e\) since \(n_1,c,e,n_9\)
form \(H_4\). The projected square is
\(3/4-1/(4(1-w))<.027\). Hence
\[
 R-\sqrt{1+R^2-.45}\,X_{10}
             -\sqrt{.20(1-X_{10}^2)}
   \le F(e+n_9/2)<\sqrt{.61(.027)}<.129.
\]
Indeed the spatial vector of \(e+n_9/2\) has squared
norm \(R^2+.75\), with only .20 perpendicular to
\(U_{10}\). This already gives \(X_{10}>.684\).

We need the additional upper bound
\[
                         X_5<.8965 .                       \tag{31}
\]
Write \(K=U_5\cdot U_{10}=1/\sqrt{12}\). If
\(X_5\ge m=.8965\), then
\(X_{10}\le Km+\sqrt{(1-K^2)(1-m^2)}<.684\).
Thus we are in case I. Take
\[
 W=e+1.4(c+a n_1)=H p-V,\qquad
 W^2=1-1.4+1.96(1-w)<.2772 .
\]
Put \(P=V\cdot U_5\).
By (29) we need \(x\cdot V>H-.3591\).
In case I, (30) gives
\(2.232<H<2.236,\ 1.079<P<1.081\).
But
\[
 x\cdot V\le m P+\sqrt{(1-m^2)(H^2+W^2-P^2)}<1.871,
\]
using monotonicity for \(X_5\ge m\).

This proves (31).

### The fifth opposite is forced

Write \(d=S p-v\) for this wall with retained cost \(q\).
There is at most one left contact of weight \(u\) at
\(j\le4\) and one right contact of weight \(\delta\)
at \(k\ge6\). Terms for absent contacts are zero. Then
\[
 \begin{split}
 q&=2j(5-j)u^2/5+(k-5)(11-k)\delta^2/3,\\
 g&=-c\cdot d=s S-k_5\sqrt{S^2+1-q}-\eta,\qquad
          \eta=2a(5-j)u/5.
 \end{split}                                               \tag{32}
\]
The last term is the product of the two left projections
after deleting 5. Dividing by \(\sqrt{1-q}\) shows that
\[
  z=\frac{g+\eta}{\sqrt{1-q}}<.511 .
\]
Indeed (28),(31) give \(S/\sqrt{1-q}<2m/(1-m^2)\);
substitute this into \(s y-k_5\sqrt{1+y^2}\), increasing
in \(y\). At \(g>0\) the only possibility would be
\(g=.5,\ q=0\), since any retained contact costs at
least .4. Then \(S>.5/(s-k_5)>8.5\). The \(H_3\)
comparison on \(n_1,c,d\) gives \(F(d)<.359\), hence
\(X_5>(S-.359)/\sqrt{1+S^2}\), impossible.

Thus \(g=0\). A left contact is restricted to a simple
at 4. In fact a simple at 3 or a double at 4 already
gives \(z\ge 2a/(5\sqrt{.4})>.511\), and all other
nonzero alternatives give at least this value, apart
from the stated simple. If there is no left contact,
the actual weight at 5 is
\[
       \sqrt{1-q}\,\frac{s}{\sqrt{D_5(s^2-k_5^2)}}
                         -(11-k)\delta/6 .
\]
The fraction lies in \((.858,.861)\), a forbidden gap.
A simple at 6 or 10 gives respective values in \((0,.5)\)
or \((.5,1/\sqrt2)\). At 7,8,9 they are in \((0,.5)\).
A double at 6 or 10 gives a negative value or one in
\((0,.5)\). These are all possibilities on \(A_5\).

With a simple at 4 the only additional possibilities are
a simple at 6 or 10. In either case \(q=49/60\) and
\[
 S=\frac{s\eta+k_5\sqrt{\eta^2+(s^2-k_5^2)(1-q)}}{s^2-k_5^2}.
\]
At 10 the actual weight at 5 is
\(\sqrt{(S^2+1-q)/D_5}-2/5-1/12=a\), by substitution.
At 6 one must subtract another \(1/3\), impossible.
At 10 we have \(2.986<S<2.990\), and (28) gives
\(X_5>.866\).

In this last case clear \(n_5,n_6,n_7\) from \(d\)
and denote the result by \(d'=S p-V'\).
These four walls form \(H_4\). Thus
\[
  (d')^2=1-3w/2,\qquad F(d')<\sqrt{.61(1-3w/2)}<.106 .
\]
But \(V'\cdot U_5=\sqrt{S^2+1-q}-1.5a/\sqrt{D_5}<2.502\)
and \(V'\cdot U_{10}<1.491\). Thus
\[
  x\cdot V'
  \le |V'+2U_5+1.75U_{10}|-2(.866)-1.75(.662)<2.88 ,
\]
contradicting \(x\cdot V'>S-.106\).
For the numerical comparison use the exact \(S\)
above, \(2.987<S<2.989\), \(|V'|^2=S^2+1-3w/2\).

This leaves precisely the fifth wall of the prefix
example, namely \(v=\omega_4/2+\beta\omega_5\),
\(1.077<\beta<1.078,\ 3.361<S<3.364\).

### Transferring the negative Schur comparison to the other end

The timelike vector \(d+\beta n_5=S p-Y\) satisfies
all actual wall inequalities. Thus with \(U=Y/|Y|\)
\[
   x\cdot U\ge\frac{S-\sqrt{\beta^2-1}}{\sqrt{S^2+1-\beta^2}}
             >.886,\qquad
   U\cdot U_{10}<.300,\qquad U\cdot U_9<.447 .
\]
The last two products just use \(Y\cdot U_i=v\cdot U_i\)
for \(i\ne5\). Therefore \(X_{10}<.71\) by the two-vector
bound, and
\[
  X_9\le |U_9+2.3U+.9U_{10}|-2.3(.886)-.9(.662)<.775
                                                               \tag{33}
\]
using \(U_9\cdot U_{10}=\sqrt{9/20}\).
Only (30) remains. In case II the old weight at 10 is
dotted, so the ninth opposite differs. Shadow gives
\(t_9\ge\sqrt{D_9}(\beta+1)/(2R)>.99\), contradicting
(33) by (28). Hence \(e\) has case I.

### The ninth opposite fails the product tests

Write this last wall as \(f=T p-v_f\). Its retained
contacts are \(u\) at 10 and at most one \(\delta\)
at a position \(j\) in \(1,\ldots,8\).
Put \(q=u^2+j(9-j)\delta^2\cdot 2/9\),
\(A=\sqrt{T^2+1-q}\), and \(b=\beta_E\sqrt{D_9}/2\)
where \(\beta_E\) denotes the case I weight in (30).
Now \(1.278<b<1.281\) and
\[
 \begin{split}
     g=-c\cdot f &=sT-k_9 A-\eta,\quad
             \eta=2a(9-j)\delta/9,\\
     l=-e\cdot f &=RT-b A-\beta_E u,\\
     T&<3.882\sqrt{1-q}
 \end{split}                                                \tag{34}
\]
by decomposition along \(U_9\), and (28),(33).
Both products are increasing functions of \(T\) for fixed
retained data.

If \(u\ge1/\sqrt2\), \(l\ge0\) would require
\(T>\beta_E u/(R-b)>2.88\), above the cap in (34).
If \(u=.5\) and a left contact occurs, it is simple at
1 or 8 by the remaining budget, so \(1-q=11/36\).
Already at \(T=2.15\), above the cap, \(l<0\).
For \(u=.5\) alone, \(l\ge.5\) requires \(T>3.47\),
again impossible. Thus \(l=0\), giving
\(2.54<T<2.61\) by substitution in (34). But then
\(.65<g<.71\), more precisely \(g<.707\) at \(T=2.61\),
in the forbidden gap above .5.

Now \(u=0\). A left contact permits only \(j=1,2,7,8\)
simple, or \(1,8\) double. At 1 double and 2 simple,
\(T\ge\eta/(s-k_9)\) already fails (34).
At 1 simple or 7 or 8 with either permitted weight
use
\[
       T=\frac{s(g+\eta)+k_9\sqrt{(g+\eta)^2+
                      (s^2-k_9^2)(1-q)}}{s^2-k_9^2}.
\]
At 1 simple only zero is allowed for \(g\) by the last
inequality of (34). At 7 simple or 8 double it is again
zero, and at 8 simple only 0 or \(1/2\) is possible.
The following entries use the displayed formula and
the native weight \(A/\sqrt{D_9}-j\delta/9\).

| \(j\) | \(\delta\) | \(g\) | \(T\) | impossible contact |
|---|---|---|---|---|
| 1 | \(1/2\) | 0 | \((2.68,2.695)\) | \(.78<l<.809\) |
| 7 | \(1/2\) | 0 | \((.73,.75)\) | native in \((0,.5)\) |
| 8 | \(1/2\) | 0 | \((.54,.56)\) | native in \((0,.5)\) |
| 8 | \(1/2\) | \(1/2\) | \((2.22,2.24)\) | \(.59<l<.64\) |
| 8 | \(1/\sqrt2\) | 0 | \((.51,.54)\) | native negative |

Finally with no retained contact the ninth wall is pure.
Its own weight must be heavy since a simple fails the
norm test. Double gives the affine star, so it is at
least a five, which makes \(g>0\). At \(g=.5\) the
formula gives \(1.96<T<1.99\), whence \(0<l<.5\).
For finite \(g\ge1/\sqrt2\) use \(T>2.69\) and (29)
on \(f+gc\), giving \(X_9>(T-.45)/\sqrt{1+T^2}>.775\).
For \(g>1\), (34) gives \(T>3.65\). The feasible
vector \(c+gf\) requires
\(F(f)<\sqrt{1-1/g^2}\le g/2<(s-k_9)T/2\).
The middle inequality follows by squaring \((g^2-2)\).
Thus \(X_9>(1-(s-k_9)/2)T/\sqrt{1+T^2}>.83\).
This proves the proposed exclusion of the terminal five.

## The terminal five in \(A_9\)

**Proposed claim.** The pure terminal five is impossible
in the connected \(A_9\) as well. The cross-chain comparison
now needs both of the last two walls even to restrict the
fifth wall. We give the detailed scalar bounds since a few
of the label gaps are small. Use (28),(29) in dimension nine
with
\[
 C_{ij}=i(10-j)/5\quad(i\le j),\qquad
 c=sp-a\omega_1,\quad a=\cos(\pi/5),\quad
 s^2=1.8w-1,\qquad k_i=a C_{1i}/\sqrt{D_i}.
\]
Use the same \(b_7=.535,\ b_6=.39\) as above and
\(b_5=.30\). The last follows from the individual rank
prices for one or two components and \(3(2-\sqrt3)/2\)
for three or more.

### A direction supplied by the fifth wall

We first produce a unit vector \(U\) with \(x\cdot U\ge r\).
The bounds in each row apply simultaneously. The columns
headed by indices are upper bounds on \(U\cdot U_i\).

| row | \(r\) | 1 | 2 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| P | .875 | .394 | .59 | .682 | .5195 | .3464 |
| Q | .9595 | .394 | .59 | .663 | .622 | .543 |

Also \(a U\cdot\omega_1<.427\), \(U\perp n_1,n_2,n_3,n_7\)
and \(U\cdot n_6\ge0\). To verify these bounds take the
fifth wall \(d=S p-v\), with notation as in (32) but on
two retained copies of \(A_4\). The right cost becomes
\(2(k-5)(10-k)\delta^2/5\) and the right correction
to the weight at 5 is \((10-k)\delta/5\).
If \(z=(g+\eta)/\sqrt{1-q}\ge.5\), (28) gives \(X_5>.89\)
since \(z=s y-k_5\sqrt{1+y^2},\ y=S/\sqrt{1-q}\).
Take \(U=U_5\) in row P.

Otherwise \(g=0\) and any left contact is simple at 4
as before. Without it, the fraction for the effective
weight at 5 is \(s/\sqrt{5(s^2-k_5^2)}\in(.868,.870)\).
Alone this misses the label spectrum. Multiplication by
\(\sqrt{1-q}\) and subtraction of the right correction
give weights negative or in \((0,.5)\) or \((.5,1/\sqrt2)\)
for all four simple positions and either double end.

For a simple at 4 without right contact we get the wall
of the nine-dimensional prefix example. Put
\[
         U=(v-\beta n_5)/\sqrt{S^2+1-\beta^2}
\]
in row P. Here \(1.087<\beta<1.088\) by the same quadratic.
Project \(d\) off \(n_5\) to obtain the bound on \(x\cdot U\)
as for (33). The remaining case requires a simple at 6 or
9 with \(q=.8\). At 9 the weight at 5 is \(a\), by the
formula following (32) with the new data. At 6 it is
\(a-.3\), impossible. Thus at 9 take row Q with
\[
          V=v-a(1.5 n_5+n_6+.5 n_7),\quad U=V/|V|,
          \quad S^2=5(a+.5)^2-.2 .
\]
The \(H_4\) comparison gives
\(x\cdot U\ge(S-\sqrt{.70(1-1.5w)})/\sqrt{S^2+1-1.5w}>.9595\).
All tabulated products follow by substitution. In particular
for both rows we get
\[
                 X_9<.759                                    \tag{35}
\]
from \(r\kappa+\sqrt{(1-r^2)(1-\kappa^2)}\) with \(\kappa\)
the last entry. We will also use the same inequality at
arbitrary scale. If \(U\cdot V\le P\le r|V|\), then
\[
     x\cdot V\le rP+\sqrt{(1-r^2)(|V|^2-P^2)} .               \tag{36}
\]

### The ninth wall

Write \(e=Rp-v_e\), \(\gamma=-c\cdot e\).
The following three alternatives suffice, with
\(b=v_e\cdot U_8\).

| case | \(v_e\) | \(\gamma\) | \(R\) | \(\beta\) | \(b\) |
|---|---|---|---|---|---|
| I | \(\beta\omega_9\) | .5 | \(1.764,1.765\) | \(1.511,1.513\) | \(1.351,1.353\) |
| II | \(\beta\omega_9\) | \(1/\sqrt2\) | \(2.424,2.427\) | \(1.954,1.958\) | \(1.747,1.752\) |
| III | \(\beta\omega_9+\omega_1/2\) | 0 | \(2.429,2.432\) | \(1.837,1.842\) | \(1.754,1.760\) |

Pairs of numbers in these columns denote open intervals.
For verification, if there is an extra weight \(\delta\)
at \(j=1,2,7,8\), put
\[
 q=2j(9-j)\delta^2/9,\qquad
 h=\gamma+2a(9-j)\delta/9,\qquad D=s^2-k_9^2 .
\]
Use zero correction without an extra contact. Then
\[
        R=\frac{sh+k_9\sqrt{h^2+D(1-q)}}D,\qquad
        \beta=\frac{\sqrt{R^2+1-q}}{\sqrt{1.8}}-j\delta/9.
                                                               \tag{37}
\]
Deletion 9 and the norm and affine tests again require
\(\beta>0\) with at most a simple at the four indicated
positions or a double at 1 or 8. Equation (35) requires
\(R<3.59\sqrt{1-q}\). This rules out both doubles using
the norm with \(\beta\ge.5\) at 8 and \(h\ge8\sqrt2\,a/9\)
at 1. At 2 simple, \(\beta\ge1/\sqrt2\) and the product
with \(c\) requires \(sR\ge a(.8+.2\beta)\), too large.
At 7 simple, \(\beta\ge1/\sqrt2\) makes \(\gamma>0\),
and (37) at \(\gamma=.5\) is too large. At 1 simple
only zero survives.

In the pure case and with a simple at 8, the minimum
weights \(a,1/\sqrt2\), respectively, make \(\gamma>0\).
For the simple at 8 the formula is
\(R^2=1.8\beta^2+1.6\beta-.2\) with
\(\gamma=sR-a(\beta+1)/5\). If \(\gamma\ge1/\sqrt2\),
then \(\beta>1.63\) and (28) violates (35). At
\(\gamma=.5\) one has \(1.15<\beta<1.16,\ 2.005<R<2.020\).
Clear \(c,n_1,n_8\) from \(e\) in their \(H_4\).
The projected square is \(3/4-1/(4(1-w))\), so
\[
   F(e+n_8/2)<.137.
\]
Its spatial part is
\((\beta+1/4)\omega_9+\omega_7/4\), with squared length
\(R^2+.75\). In (36) use \(P=1.006\) or \(1.371\)
for rows P or Q, respectively, giving \(x\)-product
below \(1.84<R-.137\). This excludes that contact too.

For pure \(e\) with finite \(\gamma\ge a\), (37) gives
\(R>2.75\). Also \(F(e)<\sqrt{.465(1-w)}\) by (29),
contradicting (35). For \(\gamma>1\) we have
\(3.3<R<3.59\), whence
\(\gamma=sR-k_9\sqrt{1+R^2}<1.07\).
This requires \(F(e)<\sqrt{2(\gamma-1)}\) by feasibility
of \(e+c\), while (35) gives \(F(e)>.67\).
This proves the three alternatives.

### Bounding the eighth coordinate

In I the \(H_3\) comparison on \(e,c,n_1\) gives
\(F(e)<.411\) and thus \(X_9>.666\). We also have
\[
     W=e+1.4(c+a n_1)=H p-V,\qquad
     W^2<.2772,\qquad x\cdot V>H-\sqrt{.61(.2772)}>1.94.
\]
In row P, \(|V|^2<5.83,\ V\cdot U_8<1.607,\ V\cdot U<1.303\)
by the table above. Consequently
\[
 X_8\le|U_8+1.4 U+.28 V|-1.4(.875)-.28(1.94)<.84.
\]
Row Q gives \(X_8<.82\) directly by (36).
In II, (29) gives \(F(e)<\sqrt{.465/2}\), and in III
use (28). In both cases \(X_9>.737\). Therefore
\[
 X_8\le|U_8+i U+j U_9|-i r-j(.737)<.795
\]
using \((i,j)=(2.7,1.6),(4,1.75)\) in P,Q respectively.
Here and below \(U_8\cdot U_9=2/3\).

### Conditions on the eighth wall

Write \(f=T p-v_f\) and \(u=-f\cdot n_9\).
Besides the weight at 8, write \(\delta\) for the
possible left contact at \(j\le7\). Put
\[
 q=u^2+j(8-j)\delta^2/4,\quad A=\sqrt{T^2+1-q},
 \quad\eta=a(8-j)\delta/4,\quad D=s^2-k_8^2 .
\]
As before absent terms are zero. We need
\[
 \begin{split}
 g=-c\cdot f&=s T-k_8 A-\eta,\\
 l=-e\cdot f&=R T-b A-\beta u-\epsilon (8-j)\delta/8,\\
 T&<M\sqrt{1-q},\qquad
 M=\begin{cases}5.707&\text{in I},\\4.322&\text{in II, III}.\end{cases}
 \end{split}                                               \tag{38}
\]
Here \(\epsilon=1\) in III and zero otherwise. The first
two functions increase in \(T\). Any stated range at fixed
\(g\) can equivalently be checked from
\[
        T=\frac{s(g+\eta)+k_8
                   \sqrt{(g+\eta)^2+D(1-q)}}{D}.             \tag{39}
\]
The numerical estimates below use
\(.42203<s<.42204,\ .18090<k_8<.18091,\)
\(.14538<D<.14540,\ .809016<a<.809018\).
For fixed \(l\) bounds on \(T\) use its formula in (38)
at the two endpoints, or (39) with \(s,k_8,D,g+\eta\)
replaced by \(R,b,R^2-b^2,l+\beta u+\epsilon(8-j)\delta/8\).

### A retained contact at 9

First take \(u>0\). From \(l\ge0\),
\(T\ge\beta u/(R-b)\). This already excludes
\(u\ge\sqrt3/2\) even without any left contact. With a
left contact only \(u=.5,\ \delta=.5,\ j=1,7\) can occur,
since \(u=1/\sqrt2\) and \(q\ge15/16\) fail the same bound
and larger weights fail deletion. Then \(q=11/16\).
At \(j=1\) the upper bound in (38) leaves only \(g=0\)
and at \(j=7\) only \(g=0,.5\).
The zero at 7 has \(T<1\), impossible. At 1 with zero
use \(2.96<T<2.99\), and at 7 with .5 use
\(2.52<T<2.56\). These both violate the cap in II, III.
In I they both give \(0<l<.5\).

With no left contact \(q=u^2\). For clarity, the following
are the low possibilities for \(l\), with the resulting
failed gap test on \(g\).

| case | \(u\) | \(l\) | \(T\) | \(g\) |
|---|---|---|---|---|
| I | .5 | 0 | \(2.31,2.38\) | \((.5,1/\sqrt2)\) |
| I | .5 | .5 | \(3.38,3.43\) | \((1/\sqrt2,a)\) |
| I | \(1/\sqrt2\) | 0 | \(2.83,2.91\) | \((.5,1/\sqrt2)\) |
| I | \(a\) | 0 | \(3.09,3.19\) | \((1/\sqrt2,a)\) |
| II, III | .5 | 0 | \(1.80,1.98\) | \((0,.5)\) |
| II, III | .5 | .5 | \(2.40,2.70\) | \((.5,1/\sqrt2)\) |
| II, III | \(1/\sqrt2\) | 0 | \(2.17,2.50\) | \((.5,1/\sqrt2)\) |
| II, III | \(a\) | 0 | \(2.18,2.55\) | \((.5,1/\sqrt2)\) |

For \(u=a\) no larger \(l\) fits (38).
At \(u=1/\sqrt2\) the only other possibility is \(l=.5\).
In II, III we get \(2.80<T<3.06\), hence the only possible
weight for \(g\) is \(1/\sqrt2\). This makes the path
\(c,f,n_9\) affine. In I we have \(3.95<T<4.04\), hence
\(.92<g<1\).

For the rest of this paragraph let \(p_8=.84\) in I and
\(.795\) otherwise. An inequality used for \(u>0\)
without left contact is
\[
 F(f)>T-p_8 A-u(\sqrt{1.8}(.759)-\sqrt{.8}\,p_8).
                                                               \tag{40}
\]
Indeed \(x\cdot n_9=\sqrt{1.8}X_9-\sqrt{.8}X_8\).
This excludes the preceding \(.92<g<1\) by (29),
since (40) is above .38 and \(F(f)<\sqrt{.465(1-g^2)}\).
It remains to handle \(u=.5,\ l\ge1/\sqrt2\).

* In I, for \(l<1\) we have \(3.84<T<4.55\)
  and \(g>.90\). A finite \(g\) gives \(F(f)<.30\)
  by (29), contradicting (40). If \(g>1\) then
  \(T>4.14,\ g<1.09\), so
  \(F(f)<\sqrt{2(g-1)}<.425\) by the feasible sum
  \(c+f\), again impossible by (40). If \(l>1\) then
  \(4.45<T<4.95,\ l<1.22\). The feasible sum \(e+f\)
  gives \(F(e)+F(f)<.664\), contradicting (40)
  and \(F(e)>1.764-2.029(.759)>.22\).
* In II, III, \(l<1\) requires \(T>2.70\).
  We have \(F(e)>.29\) in both cases from (35) and
  \(x_1<s/\sqrt{2w}<.369\).
  Thus \(F(f)+lF(e)>.288+.29/\sqrt2>\sqrt{.465/2}\),
  using (40), contrary to (29). If \(l>1\) then
  \(3.10<T<3.75\), so \(1/\sqrt2<g<1\). Thus
  \(g\ge a\) and \(T>3.35\). Now \(F(f)<.401\)
  by (29), whereas (40) gives \(F(f)>.43\).

### No retained contact at 9

From now on \(u=0\). The left inverse permits only
a simple at \(1,2,3,5,6,7\) or double at \(1,7\).
Use \(g<(s-k_8)M\sqrt{1-q}-\eta\).
This is negative at 1 double and 3 simple.
At 1,2,5,6 simple and 7 double it requires zero.
The weight at node 8 equals \(A/\sqrt{3.2}-j\delta/8\).
Substitution in (39) rules out the positions and weights
shown below, also including zero product at 7 simple.

| \(j\) | \(\delta\) | \(T\) | weight at 8 |
|---|---|---|---|
| 5 | .5 | \(1.26,1.29\) | \((0,.5)\) |
| 6 | .5 | \(.92,.95\) | \((0,.5)\) |
| 7 | .5 | \(.65,.70\) | \((0,.5)\) |
| 7 | \(1/\sqrt2\) | \(.64,.68\) | negative |

At 2 simple \(2.55<T<2.56\), violating the cap except
in I. There \(.98<l<1\), impossible since (29) would
give \(F(e)<\sqrt{.465(1-l^2)}<.14\).

For 7 simple with \(g>0\), the choice .5 gives
\(2.57<T<2.576\). In I this puts \(l\) strictly between
\(\cos(\pi/7)\) and \(\cos(\pi/8)\). We treat II, III
below. For \(g\ge1/\sqrt2\) the smaller cap in (38)
excludes II, III. In I the value \(\sqrt3/2\) makes
\(c,f,n_7\) affine, and \(g\ge\cos(\pi/8)\)
exceeds (38). There are just three tests left on this
side. In each, project \(f\) off \(c\) and the old
chain ending in 7 shown in the table, obtaining \(H p-V\)
of square \(h\), where \(H=T+gs\).

| \(g\) | retained chain | \(T\) | \(h\) | upper bounds on \(U\cdot V\) in P,Q |
|---|---|---|---|---|
| \(1/\sqrt2\) | \(2,\ldots,7\) | \(3.40,3.43\) | \(1/14\) | \(2.17,2.53\) |
| \(a\) | \(6,7\) | \(3.81,3.85\) | \(2/3-w\) | \(2.68,3.00\) |
| \(\cos(\pi/7)\) | \(7\) | \(4.19,4.23\) | \(3/4-g^2\) | \(2.92,3.27\) |

For verification,
\[
 v_f=(A-\tfrac7{16}\sqrt{3.2})U_8+\sqrt{4.2}\,U_7/2 .
\]
To project, add \(ga\omega_1\) to \(v_f\) and subtract
the half-dual of the retained chain at 7. In the first
line the subtraction in the \(U\)-product is at least
.255 in P and .162 in Q. Indeed the coefficient of
\(n_i\) is \((i-1)/7\) on \(2,\ldots,7\). In P the
subtraction is \(4/(7\sqrt5)\) for \(U=U_5\) and
\((1.5+4\beta)/(7|v-\beta n_5|)\) for the other choice
of prefix direction, using the fifth wall's \(\beta\).
In Q use the product at node 4. In the other two lines
the subtractions are nonnegative. This gives the two
columns directly. By the Schur comparison,
\(x\cdot V\ge H-\sqrt{|h|}\), above \(3.42,4.03,4.32\)
respectively. But (36) with \(|V|^2=H^2+h\) gives
upper bounds below \(3.40,3.94,4.30\) in either column.

### Completing the remaining product tests

For \(j=1\) simple, \(g=0\) gives \(3<T<3.01\).
In II and III, both this case and the preceding
\(j=7,\ g=.5\) have a particularly short projection.
In the first project \(f\) off \(n_1,c\) and in the
second off \(n_7,c,n_1\), giving \(H p-V\).
Put \(d_0=1/(2(1-w))\).
The following bounds are included to give linear
certificates with the same original \(x\).

| \(j\) | vector projected | \(|V|^2\) upper | \(V\cdot U_9\) upper | \(V\cdot U\) upper P,Q | \(x\cdot V\) lower |
|---|---|---|---|---|---|
| 1 | \(f+d_0(n_1+ac)\) | 12.58 | 2.22 | 2.33, 2.64 | 3.08 |
| 7 | \(f+n_7/2+d_0(c+a n_1)\) | 10.21 | 1.97 | 2.31, 2.50 | 3.04 |

The first square is \(1-d_0/2\), the second \(3/4-d_0/2\).
The lower bounds use (29) with \(b_6,b_5\), respectively.
For the upper bounds at 1 use
\(v_f=(A-\sqrt{3.2}/16)U_8+\sqrt{1.8}\,U_1/2\).
At 7 use the expression above. Now
\[
           x\cdot V\le|V+i U+5U_9|-ir-5(.737)
\]
with \(i=8\) in P and 13 in Q. Substitution of the
upper columns gives less than the stated lower bound
on each line.

With no retained contact, \(f\) is pure, so \(g>0\)
by the norm and affine tests on its own weight.
For \(g=1/\sqrt2\) we have \(3.04<T<3.07\),
and (29) on \(f+gc\) gives
\(X_8>(3.04-\sqrt{.465/2})/\sqrt{1+3.04^2}>.795\).
For finite \(g\ge a\) use \(T>3.45\) and
\(F(f)<\sqrt{.465(1-w)}\) to obtain \(X_8>.84\).
For \(g>1\), \(T>1/(s-k_8)>4.14\). As in rank ten
the feasible vector \(c+gf\) gives
\(F(f)<g/2<(s-k_8)T/2\), hence \(X_8>.85\).
For \(g=.5\) one has \(2.232<T<2.236\), giving
\(.60<l<.67\) in I.

Finally the three remaining combinations have \(l>1\).
Use the feasible vector \(e+f\) of height \(H=R+T\)
and spatial part \(V=v_e+v_f\) with \(|V|<H\).
The \(l\) bounds are by (38), and the next columns use
the actual supports in the two direction rows.

| profile of \(f\) | case | \(l\) | \(H\) | upper \(V\cdot U\) in P,Q |
|---|---|---|---|---|
| \(j=1,\ g=0\) | I | \(1.08,1.13\) | \(4.764,4.775\) | 2.53, 3.24 |
| pure, \(g=1/\sqrt2\) | I | \(1.01,1.08\) | \(4.804,4.835\) | 2.39, 3.12 |
| pure, \(g=.5\) | II, III | \(1.07,1.15\) | \(4.656,4.668\) | 2.41, 3.14 |

In the last line use (37) with \(2.424<R<2.432\)
and the corresponding \(b\) in each case separately.
The necessary lower bound \(H-\sqrt{2(l-1)}\)
exceeds \(4.25,4.40,4.10\) respectively. In contrast
(36) gives upper bounds below \(4.20,4.16,4.06\)
in both columns. This completes the proposed terminal-five
argument in rank nine.

## Only the simple end contacts in the first pair of \(A_{10}\)

At the light end of \(A_{10}\), at most **one** of the first
two opposites can touch the remaining chain \(T=(3,\dots,10)\).
If it is the first wall the contact is simple at 10. If it is
the second, the contact is simple at 3 or 10. Combined with the
preceding reductions this requires exactly one of these attachments.
The following hand argument uses (29) and the original choice
\(\sum_{i=1}^5 x_i^2\le1/2\) in the coordinate realization.

### A projection identity for the first pair

Call the two distinct unit walls \(c_1,c_2\). Project them off
\(T\) and divide by the resulting lengths \(\sqrt{1-Q_i}\).
In the orthonormal spatial basis \(n_1,U_2\) write the two
new normals as
\[
   S p-e n_1-D U_2,\qquad s p-b n_1-B U_2.
\]
Here \(e,b\) are the original contacts at 1 divided by the
corresponding lengths. To obtain \(D,B\), use \(\sqrt{D_2}=6/\sqrt{11}\)
times the effective weight at 2, divided by that same length.
The effective weight is the actual weight at 2 plus half the
contact at 1 plus \((11-j)\delta/9\) for a contact \(\delta\)
at \(j\) in \(T\). In particular \(e>1\) by the previously
proved restrictions on the first wall. Put
\[
 v=e^2-1,\quad S=\sqrt{v+D^2},\quad h_2=s^2/(1-b^2).
\]
If the negative product after normalization is \(G\), then
\[
 Ss=DB+eb+G,\qquad B^2=s^2+1-b^2,\qquad
 s=\frac{S(eb+G)+D\sqrt{(eb+G)^2+v(1-b^2)}}v.                \tag{41}
\]
The positive sign is forced by \(Ss\ge eb+G\). The axial
and two-wall cosines are each at most \(29/7\). This follows
from the squared projection bound \(11/18\) on the first two
axes. In particular \(h_2\le792/49\).

### The second wall cannot meet node 9

Deletion 2 permits just a simple at 9 and no contact at 1
if there is a contact at 9. Write \(\beta\) for the actual
weight at 2. Two simples give an affine cycle, a double at
2 gives the affine star with 1 and 3, and a six gives an
affine path. The native diagram cannot be wholly simple.
For the remaining labels the second axial cosine is
\[
       C_2=\frac{6(\beta+1/9)}{\sqrt{11}\sqrt{2/9}}.
\]
Thus \(\beta<1\). Write \(L=x_1+x_2\), which by (28) satisfies
\[
 L\ge\sqrt{\frac{18(C_2-1)}{11(C_2+1)}},\quad
 x_3\le\sqrt{(1-L^2)/2},\quad
 x_2-x_3\ge\frac L2-\frac{\sqrt{3(1-L^2)}}2.                \tag{42}
\]
The last inequality uses the cost of \((x_1-x_2)/2\) and
\(x_3\) after fixing the sum.

* At five, \(L>.955\). Project \(c_2\) off \(n_2,n_9,n_{10}\)
  in their \(H_4\). By (29) and positivity,
  \(\beta F(n_2)<\sqrt{.61(2/3-\beta^2)}<.087\).
  But \(F(n_2)=(x_2-x_3)/\sqrt2>.15\) by (42).
* At seven, \(C_2>3.883\) and \(L>.9825\). Project \(n_2\)
  off \(n_1,c_2\) and use the negative-square comparison.
  This gives
  \[
     (L/2-x_3)/\sqrt2=F(n_2)+F(n_1)/2
                <\sqrt{\beta^2-3/4}<.249 ,
  \]
  whereas (42) gives a lower bound above .253.
* From eight on, \(L>.988\) and \(F(n_2)>.254\).
  The \(I_2\) comparison requires
  \(F(n_2)<\sqrt{.405(1-\beta^2)}<.244\).

### Other contacts of the second wall

The inverse on \(T\) permits simple contacts at \(3,4,9,10\)
and doubles at \(3,10\). At 4 the cost \(7/9\) leaves no
contact at 1 and the cycle and norm tests require
\(\beta\ge1/\sqrt2\). But already
\(\sqrt{D_2}(\beta+7/18)/\sqrt{2/9}>29/7\).
A double at 3 or 10 leaves no contact at 1 either.
For \(\beta>0\) the cosine exceeds \(29/7\) at 3.
At 10, \(\beta=.5\) gives the affine path
\(n_2,c_2,n_{10},n_9,n_8\), and \(\beta\ge1/\sqrt2\)
exceeds \(29/7\). For \(\beta=0\) use the affine star
at 3 and the norm test at 10.

For a simple at 3, a weight at 1 can only be \(1/2,1/\sqrt2\).
The latter violates the axial bound even with \(\beta=0\).
In the former case \(\beta\ge1/\sqrt2\) by the simple-cycle
test, and it too violates the bound. Indeed with actual
weight \(u\) at 1 the cosine is
\[
   C_2=\sqrt{D_2}(\beta+u/2+4/9)/\sqrt{5/9-u^2}.
\]
Thus \(b=0,\ \beta\ge1/\sqrt2,\ s>2.60\).

Suppose both walls touch \(T\). The second must touch 3
by the earlier location argument. Now (41) has \(b=0\).
For a simple first-wall contact at \(j=9,10\) write
\(\alpha=-c_1\cdot n_1,\ t=3/\sqrt{11}\).
Then
\[
 e=\alpha/\sqrt{1-Q_1},\quad D=t(e+\delta),\qquad
 (Q_1,\delta,G)=
 \begin{cases}
 (7/9,\sqrt2/3,1/\sqrt{10}) & j=9,\\
 (4/9,1/\sqrt{45},1/10) & j=10 .
 \end{cases}
\]
For each row \(s\) decreases with \(e\), since
\(D/\sqrt v,\ S/\sqrt v,\ 1/\sqrt v\) all decrease.
At 9 even \(\alpha=\cos(\pi/5)\) gives \(s<1.9\).
At 10 the next allowed label after five is at least seven,
giving \(s<2.2\). At five (41) gives \(3.36<s<3.41\),
so \(.99<\beta<1.03\), where
\(\beta=\sqrt{5/9}\sqrt{1+s^2}/\sqrt{D_2}-4/9\).
But after projecting \(c_2\) off \(n_2\) we have
\[
 F(c_2+\beta n_2)\ge
 s\sqrt{5/9}-\sqrt{(\beta+.5)^2+2(.5+\beta/2)^2}>.40.
\]
The spatial coefficients here come from uncentering on the
first three coordinates. The absolute Schur inequality gives
at most \(\sqrt{|1-\beta^2|}<.25\), a contradiction.

### The first wall cannot meet node 9

Assume now that just the first wall touches \(T\), at 9.
Keep \(e,D,t,\delta\) from the row for 9, but now \(G=0\).
The second wall has only the weight \(\beta\) at node 2
and possibly \(b\) at 1. With \(b=0\), (41) gives
\[
        D_2\beta^2=1+D^2/v .
\]
The right side decreases in \(e\). At label five on the
first wall, \(.90<\beta^2<.94\), which fails the pure second
label test (17). From label seven on \(\beta^2<.85\), also
impossible. The label part of (17) uses only the pure second
wall and the light coordinate budget.

For \(b>0\) let \(q=Cp-V\) be the opposite corner of the
first quadrilateral. Directly from (41) and orthogonality,
with \(w=\sqrt{v+b^2}\),
\[
   s=(beS+Dw)/v,\quad C^2=e^2+D^2+s^2,\qquad
   V=w n_1+\sqrt{C^2-1-w^2}\,U_2 .
\]
For example the coefficient of \(n_1\) is \((eS+bs)/C=w\).
Writing \(y=F(n_1)\), we require
\[
   C-1\le wy+\sqrt{(11/9)(.5-y^2)(C^2-1-w^2)},\qquad
   C\le(18+\sqrt{121-14w^2})/7 .                           \tag{43}
\]
The second bound maximizes the first over \(y\).

Here are useful monotonicity details for checking the
numerical bounds. Both \(s\) and \(C\) increase with \(b\).
At fixed \(b\),
\[
    s=b(e/\sqrt v)\sqrt{1+(D/\sqrt v)^2}
              +(D/\sqrt v)\sqrt{1+b^2/v}
\]
is decreasing and convex in \(e\). Indeed \(1/\sqrt v\)
and \(e/\sqrt v\) have these properties, as do the
compositions with \(\sqrt{1+x^2}\) on positive arguments
and the products of the resulting positive decreasing
convex functions. Thus \(C^2\) is convex, with second
derivative at least \(2(1+t^2)\).
At \(b=1/\sqrt2,\ e=1.85\), \(C^2>16\) and
\(|(C^2)'|<.4\), so \(C^2>15.97\) everywhere.
Since \(e>1.716\), (43) gives \(C<3.91\) at this \(b\)
and all larger \(b\), impossible.

It remains to take \(b=.5\). At \(\alpha=\cos(\pi/5)\)
we have \(s>2.56\) and the \(H_3\) on \(c_1,n_1,c_2\)
requires
\[
  \sqrt{.465(.75-\alpha^2)}>F(n_1)+F(c_2)/2
              \ge (s-\sqrt{11/18}\sqrt{s^2+.75})/2 .
\]
The left side is below .211 and the right exceeds .22.
Otherwise \(e>1.91\) by the gap at label six.
On this range \(C\) increases by convexity and
\((C^2)'(1.91)>0\). At \(e=2.05\), \(C>3.798\),
contradicting (43), hence \(e<2.05\) and \(s>2.245\).

For \(1.91<e<2\) we have \(C>3.717,\ w>1.702\).
For \(2\le e<2.05\) these bounds improve to
\(C>3.766,\ w>1.802\). The first inequality of (43)
gives \(y>.215,\ y>.26\) respectively. To check this
substitute the three bounds on \(C,w,y\) in each case.
The left minus the right increases in \(C,w\) and
decreases in \(y\) throughout the tested ranges
\(3.717\le C\le29/7,\ 1.702\le w\le1.86,\ 0\le y\le.26\),
by differentiation.

Project \(n_1\) off \(c_1,c_2\). Its negative square and
the light bound on \(X_2\) give
\[
 \begin{split}
 \sqrt{2e^2/9-.75}
   &> F(n_1)+F(c_2)/2\\
   &\ge .75y+\tfrac12(s-\sqrt{11/18}\sqrt{s^2+.75}(1-y^2))
       >.75y+.18+.93y^2 .
 \end{split}
\]
But the last expression exceeds .384 and .437 in the
two ranges respectively, whereas the left side is below
.373 and .433. This finishes the location restriction.

## An attachment to 3 forces the double and a tie in \(A_{10}\)

Keep the light end. Suppose the second opposite contacts
node 3. Then
\[
   c_2=S p-\beta\omega_2-\omega_3/2,\qquad
   S^2=(36\beta^2+32\beta+1)/11.
\]
The preceding result gives \(\beta\ge1/\sqrt2\).
In fact **\(\beta=1/\sqrt2\)**, and the first wall is
pure. In particular directions 2 and 3 have this same
opposite. The proof uses the full dotted half-line.

At five project \(c_2\) off \(n_1,n_2\) in their \(H_3\).
Uncentering the resulting three equal coefficients requires
\[
 S-\sqrt3(.5+2\beta/3)<\sqrt{.465(1-4\beta^2/3)},
\]
which fails. Six gives the affine path with \(n_1\).
For all other labels project just off \(n_2\), so
\[
 F(c_2+\beta n_2)\ge S-\sqrt{1.5\beta^2+2\beta+.75}.
\]
The right side increases for \(\beta\ge.9\), since
\(S' >6/\sqrt{11}\) and the derivative of the subtracted
term is below \(\sqrt{1.5}\). It already exceeds .35 at .9,
excluding all remaining finite labels by (29). On \(1<\beta\le1.13\)
it exceeds \(\sqrt{\beta^2-1}\) as well. Indeed their
difference decreases (\(S'<2\), the derivative of the
subtracted term exceeds 1) and it is positive at 1.13.

Suppose then \(\beta>1.13\). Write
\[
  c_1=H p-\alpha\omega_1-\epsilon\omega_2/2,
  \qquad \epsilon\in\{0,1\},\quad \alpha>1.
\]
The first corner gives
\(H^2+9S^2/5\le792/49\) since the normalized walls there
are orthogonal. With \(\epsilon=1\) the bound
\(H^2>(20+18+9)/11-1\) already contradicts this.
With \(\epsilon=0\) use \(H^2>9/11\) to obtain
\(\beta<1.22\). In this case
\[
    HS=\alpha(18\beta+8)/11,\quad
    \alpha^2=\frac{9S^2/5}{9S^2/5-9/11},\qquad
    H^2=20\alpha^2/11-1.
\]
These follow from orthogonality and the two norm equations.
In particular \(1.027<\alpha<1.033\),
\(.958<H<.970\).

The polygon on axes 2 and 3 is a quadrilateral by the
same angle estimate as for (21), since the dotted at 2
precludes a tie. Its corner has cosine at most \(5.4\).
Project off the retained old normals \(n_1,n_4,\dots,n_{10}\).
The second normal is unchanged, and in the orthogonal
directions \((n_2+n_1/2)/\sqrt{.75},U_3\) its two spatial
coefficients are
\[
 e=\beta/\sqrt{.75},\qquad
 D=\sqrt{D_3}(.5+2\beta/3),\qquad v=e^2-1.
\]
Use \(t,b\) for the height and first spatial coefficient
of the normalized third wall in the same basis. Its
negative product \(G\) with \(c_2\) is either zero or
at least .5, since \(c_2\) was unchanged. As in (41),
\[
 t=\frac{S(eb+G)+D\sqrt{(eb+G)^2+v(1-b^2)}}v,\qquad
                     t^2\le28.16-S^2 .                     \tag{44}
\]
The inequality follows by projecting \(p\) off the two
normalized walls. Here \(0\le b<1\) by deletion 3.

If \(b\ge.5\) or \(G>0\), the lower bound
\[
             t\ge (.5S+D\sqrt{v+.25})/v
\]
is impossible. The right side decreases in \(\beta\),
as both \(D/\sqrt v\) and \(S/\sqrt v\) decrease. Its
value at 1.22 exceeds 4.56, whereas (44) gives \(t<4.55\).
For the remaining \(b<.5\), the only positive possibility
is a simple at 1 with no right contact, giving \(b=1/3\).
Indeed for a weight \(u\) at \(j=1,2\) and right cost
\(q_0\) on \(4,\dots,10\), the coefficient is
\[
 b=\frac{ju}{2\sqrt{.75}\sqrt{1-(2-j)u^2-q_0}}.
\]
The smallest positive \(q_0\) is \(7/16\).

Write \(A=\alpha\sqrt{D_3}/3\), so \(.714<A<.720\).
If \(b=1/3\), (44) gives \(t>4\), using
\(D/\sqrt v>2.75,\ Se/(3v)>1.32\). But the actual
negative product of the first and third walls is then
\[
    \sqrt{.75}\left(Ht-A\sqrt{t^2+8/9}\right)-2\alpha/3,
\]
strictly between zero and .5. The subtraction is the
product from their two left projections off \(U_3\).

Finally let \(b=0\). Equation (44) gives \(t=D/\sqrt v\).
The actual negative product with the first wall is
\[
 \sqrt{1-q_0}\,\frac{HD-AS}{\sqrt v}
   =\sqrt{1-q_0}\,
       \frac{\alpha\sqrt{D_3}(\beta+1)}{3S\sqrt v}.
\]
Without the factor \(\sqrt{1-q_0}\) this lies strictly
between .5 and \(2/3\), by substitution at 1.22 and 1.13
respectively. Indeed \(\alpha\) decreases and
\((\beta+1)/\sqrt v\) decreases. The product is forbidden
for \(q_0=0\) and also for \(q_0\ge7/16\).
This excludes the whole dotted case.

At the double, deletion 3 has cost \(2/3\), giving the
claimed tie. If \(\epsilon=1\), use (41) with
\(Q_1=0,\ Q_2=4/9,\ b=G=0,\ D=3(\alpha+1)/\sqrt{11}\)
and \(s^2=9S^2/5\). This gives
\(\alpha=(s^2+9/11)/(s^2-9/11)>1.27\) and \(H>2.19\).
Now clear the old nodes other than 1,3 from the two walls.
Their normalized heights are \(H/\sqrt{.75},S/\sqrt{.5}\)
and their negative product is \(1/\sqrt3\) from the shared
contact at 2. Projection of \(p\) off these two normals has
cosine greater than 5.4, impossible. This proves purity
and fixes \(\alpha^2=(19+16\sqrt2)/(14+16\sqrt2)\).

### Moving through the double excludes the attachment to 3

In fact this fixed pair is impossible. Put
\[
 q=Cp-TU_3,\qquad T=\sqrt3 S,\quad C=\sqrt{1+T^2},
\]
the endpoint at 3, with \(S^2=(19+16\sqrt2)/11\) from
the preceding argument. It has the two components
\(B_3=(n_1,n_2,c_2)\) and \(A_7=(n_4,\ldots,n_{10})\).
The first unit dual \(U\) of this \(A_7\) uncenters globally
to \(1/\sqrt{56}\) on 1 through 3 and \(8/\sqrt{56}\)
at 4, with the rest zero. Write
\[
  r=-q\cdot n_3=\sqrt{(19+16\sqrt2)/16},\quad
  R=-q\cdot c_1=\sqrt{2\alpha^2-1},\quad L_0=\sqrt7/4.
\]
For \(R\) use the \(B_3\) inverse below. The old \(n_3\)
has tangent spatial weights \(1/2\) at \(n_2,c_2,n_4\)
and \(c_1\) has just weight \(\alpha\) at \(n_1\).

Let \(d\) close the first axis of \(A_7\) at \(q\), with
axial tangent \(\tau\) and \(y=\tau/\sqrt{1-\tau^2}\).
This wall differs from both \(n_3,c_1\) since neither
can be added to the retained \(B_3\). For checking all
the estimates below put
\[
 \begin{split}
 A(y)&=ky+\sqrt{1+y^2}/\sqrt{56},\qquad
 B(y)=8\sqrt{1+y^2}/\sqrt{56},\\
 k&=T\sqrt{11/24}=\sqrt{(19+16\sqrt2)/8},\\
 D(y)&=yq-\sqrt{1+y^2}\,U,\qquad
 N(y,u)=Cy-\sqrt{\frac{2A(y)^2+(A(y)-u/\sqrt2)^2+
                                       (B(y)+u/\sqrt2)^2}{2}} .
 \end{split}
\]
Thus \(F(D(y)+u n_3)\ge N(y,u)\) by uncentering the four
spatial coordinates. At \(\tau=.88\), the comparison for
the point \(q-\tau U\) requires
\[
 C\le\sqrt{1-\tau^2}+
 \sqrt{\tfrac12(3(k+\tau/\sqrt{56})^2+64\tau^2/56)}<3.50,
\]
impossible. Hence \(\tau<.88\) by convexity of the edge,
so \(y<1.86\).

Write \(Q\) for the cost on the retained \(A_6\) and \(P\)
for that on \(B_3\). The height of \(d\) at \(q\) is
\(s'=y\sqrt{1-Q-P}\). For the \(B_3\) use
\[
       \begin{pmatrix}
       2&2&\sqrt2\\2&4&2\sqrt2\\\sqrt2&2\sqrt2&3
       \end{pmatrix}
\]
as inverse. At positive cost there is only one simple
contact, at \(n_1\) or \(c_2\). At \(c_2\), \(P=3/4\).
Then
\[
 -d\cdot n_3=r s'-L_0\sqrt{1-Q-P+(s')^2}
                      -(3+2\sqrt2)/4<0
\]
since \(s'<.93\). At \(n_1\), \(P=1/2\).
Here \(R s'-\alpha=-d\cdot c_1<.5\) since \(s'<1.316\),
forcing \(s'=\alpha/R\in(.94,.95)\). This requires \(Q=0\)
since the least positive cost on \(A_6\) is \(3/7\).
Now the preceding formula with the subtraction changed
to \((2+\sqrt2)/4\) again gives \(-d\cdot n_3<0\).
This proves \(P=0\).

Clear the retained \(A_6\) and normalize. The result is
precisely \(D(y)\). Put
\[
 g=-D(y)\cdot n_3=r y-L_0\sqrt{1+y^2},\qquad
 l=-d\cdot c_1=R y\sqrt{1-Q}.
\]
Then \(-d\cdot n_3=g\sqrt{1-Q}\). Also
\(Q=0,3/7,5/7,6/7\) by the inverse of \(A_6\).
In particular \(g\ge0\).

We first exclude **all \(g\ge\cos(\pi/5)\)**.
For this we use
\[
 \begin{array}{ll}
  N(y,.6)>.40 & (1.11\le y\le1.27),\\
  N(y,.6)>.545y-.192 & (1.27\le y\le1.86).
 \end{array}                                               \tag{45}
\]
Indeed \(N\) is concave here. Each coordinate inside the
norm is positive and convex, so the norm is convex.
For direct endpoint checks use \(C>3.514,\ k<2.282\)
and the two coefficients \(1/\sqrt{56}<.134,\ 8/\sqrt{56}<1.070\)
in the norm. The three lower bounds are then \(.405,.505,.830\).

The assumed \(g\) requires \(y>1.11\). At \(g<1\)
with \(Q=0\), (29) gives
\(F(D(y)+g n_3)<\sqrt{.405(1-g^2)}<.375\).
If \(Q>0\), the only possible value in this range is
\(g=\sqrt{7/8}\) from the actual product spectrum.
The positive Schur comparison with the retained six
walls then gives \(F(D(y)+g n_3)<\sqrt{1/8}\).
Both contradict (45). At \(g=1\) the projection is
null, also impossible.

For \(g>1\) use \(y>1.27\), \(g<5/3\). The vector
\(n_3+gD(y)\) satisfies all wall inequalities. Indeed
it annihilates \(d\) and the six retained old walls,
has negative product with \(n_3\), and is a positive
combination of actual normals. Thus
\[
   F(D(y)+.6 n_3)\le F(D(y)+n_3/g)
   \le\sqrt{1-1/g^2}\le g/2 <.533y-.182 .
\]
The last bound uses the tangent to \(\sqrt{1+y^2}\) at
\(y=1.5\) in the expression for \(g\). This contradicts
(45) throughout the interval.

The remaining short tests use the inverse
\[
   y=\frac{r g+L_0\sqrt{g^2+r^2-L_0^2}}{r^2-L_0^2}.
\]
If \(g=0\), \(R^2y^2=7(24+16\sqrt2)/
((14+16\sqrt2)(12+16\sqrt2))\) lies between .256 and .259.
This makes \(l\) impossible for every \(Q\).
For \(Q>0,\ g>0\), only \(Q=3/7,\ g=\sqrt7/4\)
remains by the raw product spectrum. Then \(.83<l<.85\),
also in a gap.

For \(Q=0,\ g=.5\), the formula gives
\(.846<y<.850,\ .953<l<.961\). The heavy-pair comparison
requires \(F(d)<\sqrt{.405(1-l^2)}<.194\),
but \(F(d)\ge N(y,0)>.20\) by substitution at the
two endpoints and concavity. Finally \(Q=0,\ g=1/\sqrt2\)
gives \(1.02<y<1.04,\ 1.14<l<1.18\). Thus \(d+c_1\)
is feasible timelike, requiring \(F(d+c_1)<.60\).
Yet
\[
 F(d+c_1)\ge Cy+H-
  \sqrt{\tfrac12((A(y)+\sqrt2\alpha)^2+2A(y)^2+B(y)^2)}>.63 ,
\]
again by the two endpoints. This finishes the proposed
exclusion. The only remaining location in the first pair
is **one simple contact at node 10**.

## The second wall misses node 1 in the remaining \(A_{10}\) pair

This argument uses the first corner with a nondetached
chain. Keep \(S,D,e,s,B,b,v\) of (41), now \(G=0\).
Write \(c_\ell\) for whichever wall contacts 10,
\(\ell=1,2\), with actual weight \(1/2\) there. Put
\((S_\ell,e_\ell,D_\ell)=(S,e,D)\) or \((s,b,B)\)
respectively. As in (43),
\[
  q=Cp-w n_1-V U_2,\qquad C^2=1+S^2+s^2,\quad
  w=\sqrt{v+b^2},\quad V=\sqrt{C^2-1-w^2}.
\]
Assume \(b>0\). We derive incompatible bounds on
\[
  P_0=C-.282 S_\ell,\qquad W_0=w-.282 e_\ell.
\]

### A lower bound from the first two wall parameters

We have
\[
          P_0>2,\quad W_0>0,\quad P_0+.17W_0^2>2.65.       \tag{46}
\]
Here are details. Throughout \(e<3\), since
\(C^2=e^2+D^2+s^2,\ D\ge3e/\sqrt{11}\),
\(s\ge D/\sqrt v\) and \(C\le29/7\).
Use the monotonicity and convexity of \(s\) from (43).
It increases with \(D\) at fixed \(e,b\) as well.

* At \(\ell=1\), \(b\ge.5\),
  \(D=3(e+1/\sqrt{45})/\sqrt{11}\), and \(S>1.19\).
  For \(e\le1.5\), \(s>2.57\) by substitution at 1.5.
  Thus \(\sqrt{1+S^2+s^2}-.282S>2.65\), using
  \(S/C>.282\). For \(1.5\le e<3\), we have
  \[
   S>1.348e-.17,\quad s>2.15-.85(e-1.8),\quad W_0>.80 .
  \]
  The first bound follows by differentiation, and the
  second by the tangent at \(e=1.8,\ b=.5\), where
  \(s>2.17,\ -.86<s'<-.84\). Hence
  \(P_0\ge.418 S+.64s+.316>2.62\) by Cauchy.
* At \(\ell=2\), \(b\ge3/(2\sqrt5)>.67\).
  For a lower bound on \(S,s\) take \(D=3e/\sqrt{11}\)
  even if the first wall contacts 2. At \(e\le1.35\)
  we get \(s>3.34\) and \(S\ge3/\sqrt{11}\), giving
  \(P_0>2.65\). At \(1.35\le e<3\),
  \[
   S>1.348e-.31,\quad s>2.588-1.66(e-1.6),\quad W_0>.938 .
  \]
  Use the tangent at \(1.6,\ b=.67\), where \(s>2.62\)
  and \(-1.68<s'<-1.64\). For \(W_0\), its derivative
  in \(b\) is positive for \(e\le 2\). Above 2 simply
  use \(w\ge\sqrt3\). Thus
  \(P_0\ge.56 S+.49s+.30>2.51\), again sufficient.

### The comparison after moving around the first quadrilateral

At \(q\) the components are \(A_9=(n_3,\ldots,n_{10},c_\ell)\)
and the singleton \(c_{3-\ell}\). For a distinct bond among
the first three positions of the \(A_9\) take the comparison
(1) with \(M=10\). Its unit direction \(U\) lies in the
cone of the first \(j\) duals, \(j=2,3\) respectively.
We also allow the case of the second axis alone with the
larger tangent \(\lambda=\sqrt{1-.23^2}\), \(\eta=.23\).

Project \(U\) onto the old retained \(T=A_8\), writing
that projection as a vector \(u\) supported on the first
\(j\) coordinates of \(T\), minus its mean \(a=\sum u_i/9\).
Here \(a\ge0\). For the perpendicular correction use the
normalized projection
\[
    d_\ell=S_\ell p-e_\ell n_1-D_\ell U_2.
\]
It is perpendicular to \(q,T\) and the singleton.
The product of the projection of \(U\) on \(T\) with
\(c_\ell\) is \(-a/\sqrt2\), since the dual of 10 on \(T\)
is the centering of \(-\sqrt2\) times the last coordinate
vector there.
Thus the correction is
\[
        U=\operatorname{proj}_T U+\frac{3a}{\sqrt{10}}d_\ell .
\]
Consequently \(|u|^2=1+8.1a^2\) and
\(0\le a\le\sqrt{j/(81-8.1j)}\). Set
\[
 \mu=\lambda a,\quad \rho=3\mu/\sqrt{10},\quad
 P=C-\rho S_\ell,\qquad W=w-\rho e_\ell .
\]
Then \(\mu<.215,\ \rho<.204\), so \(W\ge W_0\)
and \(P>P_0+.07\) since \(S_\ell>.90\). For this last
bound at \(\ell=2\) use \(s\ge D/\sqrt v\).
Also
\[
   (V-\rho D_\ell)^2=P^2-1+\rho^2-W^2
\]
by the product of \(q\) and \(d_\ell\). Apply (1),
uncentering on the original first \(2+j\) coordinates.
On the first two the \(n_1\) term has coefficient \(W\)
and the mean correction adds \(\mu\) in each coordinate.
This requires
\[
 (P-\eta)^2\le
 W^2/2+\left(\sqrt{11/18}\sqrt{P^2-1+\rho^2-W^2}+\mu\right)^2
                  +(\lambda^2+8.1\mu^2)/2 .                \tag{47}
\]
All terms on the right increase with \(\mu\) if \(P,W\)
are fixed. Replace \(\mu\) by the indicated upper bound
in each row below. With \(c=\sqrt{11/18}\,\mu/2\) the
bound \(\sqrt h\le(h+4)/4\) on the cross term gives
\[
 0\ge (7/18-c)P^2-2\eta P+
   1/9+1.5\eta^2-5.6\mu^2-c(3+.9\mu^2)+(1/9+c)W^2.
\]

| direction | upper \(\mu\) | lower bound for the right hand side |
|---|---|---|
| first bond | .158 | \(.327P^2-.895P+.079+.172W^2\) |
| second bond | .215 | \(.304P^2-.734P-.205+.195W^2\) |
| second axis | .172 | \(.321P^2-.46P-.181+.178W^2\) |

Each row is positive by taking its tangent in \(P\) at
2.72 and using \(P+.17W^2>2.72\) from (46).
Thus the first three directions must be tied, and the
double with a simple at the third position is ruled out
by the axis option as in the initial three-deletion test.

### Ties at the moved vertex

For a pure five at the new first node \(n_3\), its
height at \(q\) is \(\sqrt{1.8\cos^2(\pi/5)-1}<.423\).
As in (3), the old \(n_2\) therefore requires
\[
              r_2=-q\cdot n_2\ge .9\cos(\pi/5)/.423>1.72.
\]
Write \(\beta=-c_2\cdot n_2\). At \(\ell=2\) the second
axis at \(p\) gives
\[
      \sqrt{D_2}(\beta+1/4+1/18)
          \le(29/7)\sqrt{5/9-1/4},
\]
so \(\beta<.97\). But
\(r_2^2\le1.8\beta^2+.2\beta-.55+.25\) by the
inverse at \(q\), impossible.

At \(\ell=1\) one has \(r_2^2=\beta^2-.55\), giving
\(\beta>1.87\). A label five on the first wall at
node 1 would give \(s>7\) already at \(b=.5\) in (41).
From label seven on, \(e>1.208,\ S>1.40,\ w>.84\).
Now \(C^2=1+S^2+D_2(\beta+b/2)^2+b^2-1>16.90\),
contrary to (43) with \(w>.84\).

For the remaining possibility, a simple at \(n_3\)
with a five at the singleton, the height is below .324.
At \(\ell=2\) the old \(n_1\) would need
\(.324w\ge\alpha\cos(\pi/5)\) where
\(\alpha=-c_1\cdot n_1=e>w\). At \(\ell=1\) the
old \(n_2\) would require
\(.324 r_2\ge\beta\cos(\pi/5)\), equally impossible,
unless that opposite is \(n_2\) itself.
This would give \(\beta=\cos(\pi/5)\). But
\[
     s=\sqrt{D_2(\beta+b/2)^2+b^2-1}
\]
is then below 1.72 at \(b=.5\), and its derivative in
\(b\) is less than \(\sqrt{20/11}\) (square the
derivative). The lower bound on \(s\) from (41) at
\(e=3,\ D=3(3+1/\sqrt{45})/\sqrt{11}\) exceeds
1.77 at \(b=.5\), with derivative at least
\(3S/8>\sqrt{20/11}\). This last tie is impossible.
We conclude \(b=0\).

### Consequences when \(b=0\)

The same moving argument also proves that the **first wall
misses node 2**. Here are the quantitative consequences.
Use \(P_*=C-.204S_\ell\), \(W_*=w-.204e_\ell\).
In each of the cases below \(P_*>2,\ W_*\ge0\).
Thus \(P_*+.17W_*^2\ge2.72\) suffices for (47) to
require the exceptional first triple ties at \(q\).

When \(\ell=1\), the first wall already misses node 2,
and the second wall is pure, so \(\beta\) has label
eight or is dotted, by (17). At \(\alpha=\cos(\pi/5)\),
(41) gives \(1.19<S<1.20,\ 2.60<s<2.68\), hence
\(P_*>2.78\). But \(r_2^2=\beta^2-.55\) with
\(\beta=\sqrt{1+s^2}/\sqrt{D_2}<1.59\) precludes the
pure five. The other exceptional tie is excluded as for
\(b>0\), since \(\beta\ne\cos(\pi/5)\).
This rules out label five for the first wall.

Suppose \(\ell=2\). The pure five at \(q\) is always
impossible. Indeed the second axis gives
\(\beta+1/18\le (29/7)\sqrt{5/9}/\sqrt{D_2}\),
so \(\beta<1.66\). Now
\[
 .423\sqrt{1.8\beta^2+.2\beta-.30}
 <\cos(\pi/5)(.9+.2\beta).
\]
Square and check the endpoints \(0,1.66\) in the resulting
convex quadratic. The left side bounds the height times
\(r_2\), but the right side is the product of the two
projections to \(A_9\), including the cost at its last node
\(c_2\). The other tie with a five on the singleton is
excluded by the old \(n_1\) exactly as before.

Write \(\epsilon/2\) for the weight at 2 of \(c_1\).
Then \(e=\alpha,\ D=3(e+\epsilon)/\sqrt{11}\), and
\(s=D/\sqrt v\). If \(\epsilon=1\),
\[
    e=1+\frac{18/11}{s^2-9/11},\qquad
    S=\sqrt{e^2-1+D^2}>D .
\]
In particular, by Cauchy,
\[
    P_* \ge .70 S+.43s+.32
       > .70(3/\sqrt{11})(2+(18/11)/(s^2-9/11))+.43s+.32
       >2.72 .
\]
For the last inequality the right side is convex in
\(s>3/\sqrt{11}\). Its tangent at 1.98 is above 2.72
for \(3/\sqrt{11}\le s\le29/7\).
Thus \(\epsilon=0\). Moreover \(s<3.07\), since
\(\sqrt{1+9/11+s^2}-.204s>2.72\) at 3.07 and thereafter.
This implies \(\beta<1.28\).

## Excluding a contact from the second wall to 10

In this case the remaining weights are
\[
    c_1=H p-\alpha\omega_1,\quad
    c_2=S p-\beta\omega_2-\omega_{10}/2,\quad
    S^2=(36\beta^2+4\beta-6)/11,\quad
    \alpha^2=S^2/(S^2-5/11).
\]
The last identity uses \(c_1\perp c_2\).
Here \(H=\sqrt{20\alpha^2/11-1}\).
We have \(\beta=\cos(\pi/5)\) or
\(\cos(\pi/7)\le\beta<1.28\), by the cycle, star and
affine tests. Neither wall closes 3. Indeed the first
is dotted at 1, and the second has deletion cost
\(4\beta^2/3+7/16>1\). Hence the polygon on 2 and 3
is again a quadrilateral.

### The third wall and the two products

Let its height be \(T\), with contact \(u\) at \(j=1,2\),
weight \(A\) at 3, and contact \(\delta\) at \(3+k\),
\(1\le k\le7\). As usual take absent contacts to be zero.
Write
\[
 \begin{split}
 q&=k(8-k)\delta^2/4,\quad
 h^2=1-(2-j)u^2-q,\quad d=1-4u^2/3-q>0,\quad
 \eta=ju/\sqrt3,\\
 P&=S/.75,\qquad e=\beta/(.75\sqrt{.75}),\quad
 v=e^2-1,\qquad D=\sqrt{D_3}(2\beta/3+1/16)/.75 .
 \end{split}
\]
As in (44), the projected second and third walls have
lengths \(.75,h\), heights \(P,T/h\) after normalization,
and spatial coefficients \((e,D),(\eta/h,B/h)\) on the
two orthogonal directions there. The negative product
\(G\) after normalization is below .59 by (16) at
\(K=\sqrt{16/27},\ C\le5.4\). Hence the actual walls
are orthogonal. Their projected product comes just from
the shared right chain, so \(G=k\delta/(6h)\).

For the following calculations put
\[
 \begin{split}
 Y&=e\eta+k\delta/6,\qquad R=\sqrt{Y^2+vd},\\
 T&=(PY+DR)/v,\qquad B=(DY+PR)/v,\\
 A&=B/\sqrt{D_3}-ju/3-(8-k)\delta/8,\qquad
                  T\le\sqrt{28.16d}.                         \tag{48}
 \end{split}
\]
These follow from \(PT=DB+Y,\ B^2=T^2+d\), and the
last bound uses the original axis 3. Both \(T,B\)
decrease in \(\beta\), since \(D/\sqrt v,Y/\sqrt v\)
decrease and \(P/\sqrt v=\sqrt{1+D^2/v}\).
The actual negative product \(m\) with \(c_1\) is
\[
 \frac m\alpha
   =\frac{eY}{\sqrt3\,v}
       +M\frac R{\sqrt v}-\frac{2(3-j)u}{3},
  \qquad M=\frac{\sqrt{D_3}(\beta/24+3/16)}
                        {.75 S\sqrt v}.                      \tag{49}
\]
Indeed \(m=HT-\alpha\sqrt{D_3}B/3-2\alpha(3-j)u/3\).
Substitute (48) and \(HS=\alpha(18\beta+1)/11\).
In particular \(m/\alpha\) decreases with \(\beta\),
as does \(m\) wherever nonnegative.

### Elimination of right contacts and large left weights

With no left contact, the only right contacts surviving
the tests \(q<1,\ G<.59\) are a simple at \(k=1,2\)
or a double at 1. At \(\beta=\cos(\pi/5)\) their respective
upper bounds on \(A\) from (48) are \(.60,.54,.04\).
The first two would leave only simple bonds, the last
only a double at 4 with the affine star there.

With two contacts, \(d>0\) and \(G<.59\) require a simple
at \(k=1\) and \(u=.5\). At \(j=2\), even \(\beta=1.28\)
gives \(T>2.57>\sqrt{28.16d}\). At \(j=1\), label five
gives \(T>3.17\), again too large. At \(\beta=.9\) we
already have \(A<.61\), leaving only simple bonds.
This removes every right contact.

For \(u=0\), (49) gives \(m=\alpha M\), strictly between
.68 and .70 at the five and below .48 from \(\beta=.9\)
on, hence impossible. With just a left contact,
the only weights are \(1/2,1/\sqrt2,\cos(\pi/5)\) and
\[
 m/\alpha=M\sqrt{d+\eta^2 e^2/v}
                 +u\left(\frac{j e^2}{3v}-\frac{2(3-j)}3\right).
\]
For \(j=1\), \(d+\eta^2e^2/v=1-u^2+u^2/(3v)\),
so the expression decreases in \(u\). At the five,
all three give \(0<m<.45\) by substitution at the
extreme weights. From \(\beta=.9\) on the double
and larger give \(m<0\). With the simple we get
\(0<m<.10\) at labels seven and eight and \(m<0\)
at \(\beta=.9396<\cos(\pi/9)\).

For \(j=2,\ u\ge1/\sqrt2\), \(T/\sqrt d\) increases
with \(u\) by (48) since \(Y/\sqrt d\) increases.
Already at \(u=1/\sqrt2,\ \beta=1.28\) we have
\(T>3.34>\sqrt{28.16/3}\).

### A triple corner for the last left contact

This leaves \(j=2,\ u=.5\). The five has \(T>5\)
in (48), above the cap. For \(\beta\ge.9\),
\[
  0<m<.97,\qquad T>2.77,\quad H>.96,\quad P>2.07 .
\]
Here use (48),(49) at .9 and 1.28.
After clearing \(4,\dots,10\), the normalized second
wall is orthogonal to both other walls, which are
unchanged. Project \(p\) off the three, obtaining
\(q'=C'p-V'\) with
\[
       (C')^2=1+H^2+P^2+(T+mH)^2/(1-m^2).
\]
As usual this point satisfies every wall by acuteness
and is supported on the first three duals. For
\(m\ge1/\sqrt2\) its cosine already exceeds 5.4.
Thus \(m=.5\).

At \(\beta=1.075,1.085\), respectively, (49) gives
\(m>.50,\ m<.50\). On that interval (48) gives
\(3.14<T<3.21,\ H>1.03,\ P>2.53\), hence \(C'>5.11\).
But now \(Z=V'\cdot U_3\) is fixed by the last two wall
equations. Eliminating \(V'\cdot U_2\) gives
\[
 \frac{Z}{C'}
 =\frac{T-S/(2\beta)}{\sqrt{D_3}(A-1/(32\beta))}
 =\frac{T-S/(2\beta)}
         {\sqrt{T^2+2/3}-\sqrt{D_3}(1/3+1/(32\beta))}
 <.925 .
\]
For example the numerator is below \(T-.87\) and
the denominator exceeds \(T-.66\). The first three
uncentered coordinates would require
\[
    (C'-1)^2\le\tfrac12((C')^2-1+3Z^2/8),
\]
which fails for \(C'>5.11\) with this estimate on \(Z\).
This excludes the attachment from the second wall.

## The last first-wall attachment in \(A_{10}\)

We now have
\[
     c_1=H p-\alpha\omega_1-\omega_{10}/2,\qquad
     c_2=S p-\beta\omega_2 .
\]
By (41) with \(b=0\),
\[
 S^2=\frac{(9\alpha+1)^2}{11(9\alpha^2-5)},\qquad
 \beta^2=\frac{10\alpha^2+\alpha-3}{2(9\alpha^2-5)}.
                                                               \tag{50}
\]
Write \(a=S/\sqrt{1+S^2}\). The pure second-wall
restriction (17) gives either label eight at 2 or
\(\beta>1,\ a^2\ge.7248\). In the latter case \(\alpha\)
has label seven through ten, since label five at 1 has
already been excluded for this attachment and \(a^2<.721\)
at \(\alpha=.9594<\cos(\pi/11)\) and thereafter.

Neither of these two walls closes 3. Indeed (50) and
(17) imply \(\alpha\ge\cos(\pi/7)\), so a deletion at
3 costs more than one already from the contact to 1
or the contact to 2, respectively. Use the same polygon
and notation as in (48), now with
\[
  e=\frac{\beta}{\sqrt{.75}},\quad v=e^2-1,\quad
  D=\sqrt{D_3}\,2\beta/3,\qquad l=-c_2\cdot c_3,
\]
where \(c_3\) is the actual third wall. The projected
product after clearing \(n_1,n_4,\ldots,n_{10}\) is \(l/h\).
The case of a positive product needs just one test.

### A positive second product

At \(l>0\), the bound \(l/h<.59\) requires \(l=.5\).
The normalized height of the projected third wall is
\(T/h\). The corner estimate at the beginning of
*Orthogonality at 2,3* gives \(S>1.76,\ T/h<3.46\).
Only the calculation up to these two inequalities is
needed there. It uses just the cosine cap \(5.4\), the
projected product of at least .5 and spatial correlation
at least \(K=\sqrt{16/27}\). The last follows from the
two spatial directions lying in the old two-axis cone.
Thus the first label is seven. A right contact makes
\(l/h\ge2/3\), impossible. A left contact requires
\(\eta/h\ge1/3\), so \(Y/h>.93\) for \(Y=e\eta+l\).
In the formula
\[
 T=(S Y+D\sqrt{Y^2+vd})/v,\qquad
           d=h^2-\eta^2=1-4u^2/3-q,
\]
this gives \(T/h>3.46\) since \(S>1.80,\ D>1.58,\ v<.75\).

With no extra contacts let \(m=-c_1\cdot c_3\).
Eliminating \(T,B\) as in (49) now gives
\[
 m=\frac{\alpha e}{2\sqrt3\,v}
                  +M\sqrt{1+1/(4v)},\qquad
 M=\frac{\sqrt{D_3}(\alpha/3+1/16-\beta^2/12)}{S\sqrt v}.
\]
In fact \(HS=\beta(18\alpha+2)/11\) and the product
of the first spatial vector with \(U_3\) is
\(\sqrt{D_3}(\alpha/3+1/16)\). At seven this gives
\(.85<m<.864\), a forbidden gap. Thus \(l=0\) always.

### The zero second product

If there is a left contact, project only off the right
chain as in (19). The normalized height is
\(t=T/\sqrt{1-q}\) and \(L=2u/\sqrt{3(1-q)}\).
The first identity in (20) is unchanged since \(c_2\)
is pure. As there \(t\le\sqrt{28.16(1-L^2)}\).
In particular for \(j=2,\ u\ge.5\) one has
\(a>.868\), and for \(j=2,\ u\ge1/\sqrt2\) one has
\(a>.94\). For either \(j\) a left contact requires
\(a>.82\), by using \(L\ge1/\sqrt3\) and \(d_j\ge B_0/2\)
in (20), where \(B_0=\sqrt{11/27}\).

This already excludes the label eight at 2 in the presence
of a left contact. Without such a contact the argument
in *The label eight* and *A retained contact at label
eight* applies unchanged. It uses just the pure second
wall, orthogonality at 2,3, the third wall and the
old walls, followed by the moved comparison. Thus only
the four finite choices of \(\alpha\) in (50) remain.

Here a simple product formula suffices for all third
walls. With \(J=(1+\alpha)(9-7\alpha)\) put
\[
     M=\frac{16\alpha^2-\alpha-9}{4\sqrt J},
       \qquad w=\frac{1}{3v}=\frac{9\alpha^2-5}{J}.
\]
The expression for \(M\) agrees with that above by
(50). As before a missing contact has weight zero. Then
\[
 m+\frac{k\delta}{8}=
 \begin{cases}
 M\sqrt{1-q} &u=0,\\
 M\sqrt{1-q-u^2+wu^2}+\alpha u(w-1)&j=1,\\
 M\sqrt{1-q+4wu^2}+2\alpha u w&j=2 .
 \end{cases}                                                \tag{51}
\]
For verification use \(Y=e\eta\), \(R=\sqrt{Y^2+vd}\),
\(T=(SY+DR)/v,\ B=(DY+SR)/v\), where \(B\) again
denotes the third spatial coefficient along \(U_3\).
The subtractions from \(HT\) are
\(\sqrt{D_3}(\alpha/3+1/16)B\) and the residuals
\(2\alpha(3-j)u/3,\ k\delta/8\). These are the inverse
products on the retained \(A_2,A_7\) at deletion 3.
Substitution gives (51).

The following intervals use (50),(51). They can be
checked by squaring, taking the four respective bounds
\((.90096,.90098),(.92387,.92389),(.93968,.93971),
(.95105,.95107)\) on \(\alpha\). For the odd labels use
\(8x^3-4x^2-4x+1=0\) at seven and
\(8x^3-6x-1=0\) at nine.

| first label | \(M\) | \(w\) | upper \(a\) |
|---|---|---|---|
| 7 | \((.340,.342)\) | \((.449,.452)\) | .88 |
| 8 | \((.422,.424)\) | \((.549,.552)\) | .866 |
| 9 | \((.482,.485)\) | \((.626,.629)\) | .866 |
| 10 | \((.527,.531)\) | \((.686,.689)\) | .866 |

With no left contact and no right one, all four \(M\)
fail the product gap. With just a right contact use
\[
   A=\sqrt{1-q}\,\frac{9\alpha+1}{4\sqrt J}
               -(8-k)\delta/8.
\]
The fraction is between 1 and 1.12. A simple at \(k=7\)
already gives \(m<0\). At \(k=1,2,3,5,6\) with a simple
and at \(1,7\) with a double we have \(A<.5\).
At zero the lone simple fails the norm or affine test,
and a lone double gives the affine star at 4 or fails
the norm at 10.

Suppose \(j=2\). Then \(a>.868\), forcing the seven,
and \(u=.5\). Without a right contact (51) gives
\(.812<m<.823\), in a gap. With a right contact,
deletion permits only a simple at \(k=1,7\), giving
\(.68<m<.70\) or \(.30<m<.32\), respectively.

Finally take \(j=1\). With no right contact the expression
in (51) decreases with \(u\). At labels eight through
ten the extreme choices \(u=.5,\cos(\pi/5)\) both give
\(0<m<.4\). At seven the simple gives \(0<m<.1\)
and a double or higher gives \(m<0\). With a right
contact both weights are simple. At \(k=7\), \(m<0\).
At \(k=1\), \(m<0\) for the seven and \(0<m<.2\) for
the other three labels. This exhausts (51).

Together with the earlier reductions this gives a proposed
hand exclusion of the **connected \(A_{10}\)** at the
full energy cap. All comparisons use one original
farthest vector, with lower-dimensional inputs as in (29).

## Completing the large first ties in \(A_9\)

The scope here is connected \(A_9\) at the original
farthest vertex, still with \(\sum_{a=1}^5 x_a^2\le1/2\),
using orientation alone. Keep the notation of *Large
labels in the first tie of a connected \(A_9\)*.
The old farthest comparison, positive wall projections,
the two gap tests, and the movement formula (1) carry
over verbatim. For support on the first \(j\le5\) duals,
the squared norm after uncentering is
\(|V|^2+j(V\cdot U_j)^2/(10-j)\), and the squared
projection bound is \(5/(10-j)\). In particular the
three-coordinate cap is six, and the three-coordinate
uncentering in (25) needs \(3/7\) in place of \(3/8\).
For the fourth old normal one must keep coordinate 5.

### The detached cases nine and ten

For the detached profiles still open in that section we
have \(u=1/2\) at nine and \(u=1/\sqrt2\) at ten. The
components at \(q'=Cp-V\) are \(H,\{d\},A_6\), where
\(H\) has label nine, ten, or five in the doubled case.
Define \(r_i=-q'\cdot n_i\), \(Z=V\cdot U_3\). The
unchanged old-wall projection identities, with the new
rank, are
\[
 r_2^2=\frac1{4(1-b)}-1+u^2,\quad
 r_3^2=A^2-4/7,\quad r_2 r_3=.5+u A,\quad
 C^2=\frac1{1-f}+4.2(A+2u/3)^2-1+4u^2/3 .
\]
In particular the following bounds follow by solving
the two expressions for \(r_3^2\) and using (22).

| effective label | \(A\) | \(C\) | upper \(Z\) | upper \(\tau\) |
|---|---|---|---|---|
| 9 | \(1.202,1.203\) | \(3.907,3.912\) | 3.54 | .85 |
| 10 | \(1.192,1.195\) | \(4.33,4.36\) | 3.92 | .81 |

For the last column let \(d'\) close the first axis
of the detached \(A_6\), with tangent \(\tau\). The
movement comparison is
\[
 C-\sqrt{1-\tau^2}\le
 \sqrt{\tfrac12(C^2-1+3Z^2/7+
              2\tau Z\sqrt{30/7}/\sqrt{42}+52\tau^2/42)}.  \tag{52}
\]
The two proposed endpoints fail this test, so no larger
tangent is possible. Identity (24) holds for \(g\)
with \(L_0=\sqrt{3/7}\). An extra contact into \(H\)
can only decrease \(s\) for fixed \(\tau\), and \(n_3\)
has no contact to \(H\). Thus
\(s(r_3-L_0/\tau)<.3\) in both cases and \(g=\gamma=0\).
If \(H\) has label five, a contact to it would have
weight .5, costing \(1/(4(1-w))\), \(w=\cos^2(\pi/5)\).
It gives \(s<.54\) since now \(\tau=L_0/r_3<.712\).
But \(n_2\) has weights .5 at both its nodes, so
\(-d'\cdot n_2=s r_2-1/(4(1-\sqrt w))<0\).
This excludes the only extra contact possible.

Now (24) gives
\[
  (g')^2=(1-Q')\frac{r_2^2 L_0^2}{A^2-1},
\]
where \(Q'\) on the retained \(A_5\) is one of
\(0,5/12,2/3,3/4,5/6\). The multiplier is between
1.32 and 1.35 at nine and between 2.12 and 2.16 at
ten. For the first interval all nonzero costs give a
gap. For the second the only nonzero cost still possible
is \(5/12\). Then \(d'\) has a simple contact at an
end of the \(A_5\). The weight at 4 is
\[
   \sqrt{\frac{1-Q'}{(12/7)(1-\tau^2)}}-\frac{5}{12}
   \quad\hbox{or}\quad
   \sqrt{\frac{1-Q'}{(12/7)(1-\tau^2)}}-\frac{1}{12}.
\]
The root lies in \((.81,.84)\), so neither is allowed.

Thus \(Q'=0\) and at the new endpoint \(q''\) there is
a detached \(A_5\). Here \(.699<\tau<.701\) at nine,
\(.706<\tau<.712\) at ten and \(s=\tau/\sqrt{1-\tau^2}\).
Exactly as at the second move after (25), the projection
of \(n_4\) gives tangent \(\sqrt{5/7}/s<1\) on the next
axis. Use the smaller tangents \(\rho=.855,.82\)
respectively. At the resulting point uncenter the first
five coordinates. The first three have norm at most
\[
 U=\frac{\sqrt{C^2-1+3 Z^2/7}}{\sqrt{1-\tau^2}}
            +\sqrt3(s/\sqrt{42}+\rho/\sqrt{30}).
\]
The fourth is \(W=7s/\sqrt{42}+\rho/\sqrt{30}\),
the fifth \(6\rho/\sqrt{30}\). We would need
\[
 \frac{C}{\sqrt{1-\tau^2}}-\sqrt{1-\rho^2}
        \le\sqrt{(U^2+W^2+1.2\rho^2)/2}.
\]
At nine the left exceeds 4.94 and the right is below
4.92, at ten they are above 5.53 and below 5.51
respectively. This excludes both profiles.

### The attached nine

At the remaining profile \(d\) has weights
\(.5,A=\cos(\pi/9),.5\) at \(2,3,9\). At \(q'=Cp-V\)
the chain is \(A_7=(n_4,\ldots,n_9,d)\), with first unit
dual \(U'\). Write \(D=t p-v\) for the normalized projection
of \(d\) off \(n_4,\ldots,n_9\), the last unit dual of
this \(A_7\). The pair \(H=I_2(9)\) remains perpendicular
to any spherical extension. Put
\[
   r=-q'\cdot n_3=\sqrt{\tfrac74(\tfrac14+A^2)+A/4-1},
   \qquad L=-U'\cdot n_3=(7/8+A/4)/\sqrt{7/4}.
\]
In (21),(22) we have \(3.585<t<3.590,\ 4.345<C<4.353\)
and \(Z<4\). For later use, uncenter on the initial three
coordinates. Then
\[
 \begin{split}
  V^\sharp&=(p_1,p_1,p_3),\qquad
   p_3=\sqrt{8/7}\,t\sqrt{1-f}<1.565,\qquad
   p_1=\sqrt{5/8}\,C\sqrt f+p_3/8<3.342,\\
  v^\sharp&=(v_1,v_1,v_3),\qquad
   v_3=\sqrt{7/2}(A+1/14)>1.89,\quad
   v_1=v_3+\sqrt{7/2}/2>2.826 .
 \end{split}
\]

Let \(d'\) be the next opposite in direction \(U'\),
of height \(s\) at \(q'\) and tangent \(\tau\). Write
\(W_4,W_5\) for the first unit duals on the old
\(A_6=(n_4,\ldots,n_9)\), \(A_5=(n_5,\ldots,n_9)\).
We have \(U'=D/7+\sqrt{48}\,W_4/7\).
Thus (52) holds with an extra \(\tau/7\) on the right
by \(F(D)<F(q')\le1\). The test fails at \(\tau=.9\)
so \(s<2.065\). If there is a retained contact of \(d'\)
at position \(j\) of the remaining \(A_6=(n_5,\ldots,n_9,d)\)
give it weight \(\delta\) and put \(Q=j(7-j)2\delta^2/7\),
using zero for missing terms. Then
\[
  -d'\cdot n_3=s(r-L/\tau)-2A\delta j/7,\qquad
                    s=\frac{\tau\sqrt{1-Q}}{\sqrt{1-\tau^2}} .
\]
Here \(d'\ne n_3\) since \(L<r\), and \(r<1.104,\ L>.838\)
force this product to vanish. For \(\delta>0\) the same
upper bound with \(s<2.065\sqrt{1-Q}\) leaves only a
simple at \(j=1\). Indeed \(j=2,\dots,5\) have \(Q\ge5/7\),
and \(j=6\) costs too much in the subtraction. A double
at 1 has \(Q=6/7\). For the simple at 1,
\(rs=L\sqrt{s^2+4/7}+A/7\) gives \(1.18<s<1.23\)
and the actual first weight
\(\sqrt{(s^2+4/7)/(7/4)}-3/7\) lies between .5 and
\(1/\sqrt2\).

Consequently \(Q=0,\ \tau=L/r\). Put
\(\lambda=1/\sqrt{1-\tau^2}\); then \(1.537<\lambda<1.543\),
\(1.168<s<1.174\). At \(q''=\lambda q'-sU'\) the
newly detached \(A_6=(n_5,\ldots,n_9,d)\) has first
unit dual
\[
     U''=\frac{\sqrt{48}}{42}D-\frac{W_4}{42}
                                  +\frac{\sqrt{35}}6 W_5 .
\]
This follows from the inverse of \(A_6\), or by using
\(U''\perp U'\) and the \(1/6\) correlation of the
first and last duals of \(A_6\).

The first tangent at \(q''\) is less than .86. Indeed put
\(\rho=.86\),
\[
       a=s/7+\rho\sqrt{48}/42,\quad
       b=s\sqrt{48}/7-\rho/42,\quad c=\rho\sqrt{35}/6 .
\]
The time coefficient of \(q''-\rho U''\) is
\(\lambda C-at\). Its spatial coefficients in the
displacement convention, uncentered, are
\[
        \lambda V^\sharp-a v^\sharp+b W_4^\sharp+c W_5^\sharp .
\]
Here \(W_4^\sharp=(1,1,1,7,0)/\sqrt{42}\),
\(W_5^\sharp=(1,1,1,1,6)/\sqrt{30}\).
Using \(.308<a<.311,\ b<1.142,\ c<.849\), they
are positive and bounded above by
\((4.63,4.63,2.17,1.40,.932)\).
Thus their product with \(x\) is less than 5.03 while
\(\lambda C-at-\sqrt{1-\rho^2}>5.04\), as required.

Let \(d''\) be this last opposite, of height \(s''\),
tangent \(\tau''\), and \(\gamma=-d''\cdot d'\).
The first wall \(d'\) has only the contact at \(n_4\)
of weight \(\lambda/\sqrt{7/4}>1\) at \(q'\).
Write \(r_4=s/\sqrt{7/4}\). The old-product identity
with \(n_4\) is
\[
 -d''\cdot n_4=s''(r_4-\sqrt{3/7}/\tau'')
                            -\gamma\lambda/\sqrt{7/4}.
\]
Since \(s''<1.69\), the product and \(\gamma\) must both
vanish. Thus \(\tau''=\sqrt{3/7}/r_4\).
Only the contact to \(d\) remains in the tangent part
of \(n_3\) at \(q''\). Put
\[
    Y=\sqrt{\frac{3/7}{r_4^2-3/7}},\qquad
    M=Y\sqrt{(12/7)A^2-1}
             -\sqrt{1+Y^2}\frac{2A}{7\sqrt{12/7}} .
\]
Then \(.47<M<.495\) from the bounds on \(s\).
With a possible retained weight \(u\) at \(j=1,\ldots,5\)
in the remaining \(A_5\), cost \(Q'=j(6-j)u^2/3\),
we require
\[
         -d''\cdot n_3=M\sqrt{1-Q'}-Auj/3 .
\]
This is negative for a double at either end and for
every simple except at 1. At 1 simple or with no
retained weight it is strictly between zero and .5.
These exhaust the inverse costs below one. Thus the
effective label nine is impossible too.

## First ties of labels seven and eight in \(A_9\)

Continue with exactly the same orientation and assumptions.
Here the ordinary labels are seven or eight, or four in a
two-contact tie with effective label eight. The restriction
to one- and two-contact shapes in *Large labels in the
first tie of a connected \(A_9\)* already holds at these
labels. Use \(K=\sqrt{7/12}, B=\sqrt{5/12}\) and
\(f=(9-5/b)/4\) as there. Deletion 3 fails for the first
wall by \(4b/3>1\) or by the cycle. Thus the projected
2,3 polygon still has four sides by the same proof
(its first projected height is less than 2.9).

The only additional possibility in the orthogonality
test is \(H=I_2(4)\). Here a positive projected product
\(G<.657\) requires a simple at 1 and no retained
right contact of the third wall, giving \(G=1/\sqrt3\).
In the orthogonal directions
\((n_2+n_1/2)/\sqrt{.75},U_3\) the normalized first
side has height \(s=\sqrt{f/(1-f)}\), first spatial
coefficient \(e=B/\sqrt{1-f}\) and second \(D=K/\sqrt{1-f}\).
The normalized other side has first coefficient \(b'\ge1/3\).
Thus by the elementary identity (41) its height is
\[
     \frac{s(eb'+G)+D\sqrt{(eb'+G)^2+(e^2-1)(1-(b')^2)}}
                 {e^2-1}>4.4 .
\]
Use \(s>1.91,\ 1.39<e<1.40,\ D>1.64\), or substitute
the exact \(f\) at \(b'=1/3\), since the formula increases
in \(b'\). This violates the cosine cap six at the
intersection. Consequently the third wall is orthogonal
to \(H\) also for the doubled label.

### The third opposite is fixed

Equations (19),(21),(22) apply with \(D_3=4.2\) and
right correction \((10-k)\delta/7\) at node \(k\).
For \(u=0\) the effective weight
\(\sqrt{f/(4.2(f-K^2))}\) lies between 1.15 and 1.16
at seven, and between .961 and .963 at eight.
The latter lies between \(\cos(\pi/11)\) and
\(\cos(\pi/12)\). The right-contact multipliers and
subtractions in the earlier nine-ten table give no
possible labels. At seven a simple at 9 would give
a weight strictly between \(1/\sqrt2\) and \(\cos(\pi/5)\),
and at eight between .5 and \(1/\sqrt2\). All other
nonzero right contacts give a negative weight or one
strictly between zero and .5.

For \(u>0\), applying the first identity in (21) at
\(t\le\sqrt{35(1-L^2)}\) gives \(\sqrt f>.85\),
and \(\sqrt f>.90\) for \(L\ge\sqrt{7/12}\).
This leaves just eight with \(u=.5\) and no right
contact. Thus again \(q'=Cp-V\) has components
\(H,\{d\},A_6\). Use the preceding detached formulas
for \(r_2,r_3,A,C,Z\), now at the following values.

| effective label | \(u\) | \(A\) | \(C\) | upper \(Z\) | upper \(\tau\) |
|---|---|---|---|---|---|
| 7 | 0 | \(1.154,1.156\) | \(2.833,2.845\) | 2.59 | .955 |
| 8 | .5 | \(1.471,1.474\) | \(4.20,4.22\) | 3.94 | .825 |

The tangent \(\tau\) is for the first opposite \(d'\)
on the detached \(A_6\). To verify its bound substitute
the endpoint in (52). At seven the right side is below
2.52 and the left exceeds 2.53. At eight one can use
the actual \(C\) on both sides. After squaring, the
left minus right increases with \(C\), and is positive
at \(C=4.20,\ Z=3.94\).

### The fourth opposite and the old second wall

Put \(L_0=\sqrt{3/7}\), \(Q\) for the cost on the
remaining \(A_5\) and \(P\) for any cost on \(H\).
Keep \(s,\gamma,g,g'\) of (24). We still have
\[
 g=s(r_3-L_0/\tau)-A\gamma,\qquad
 s^2=(1-\gamma^2-P-Q)\tau^2/(1-\tau^2).
\]
We have \(r_3<.875,1.267\), respectively. At eight,
\(s(r_3-L_0/\tau)<.70\) excludes \(\gamma>0\)
and \(g\ge1/\sqrt2\). At seven the upper bound is
below .62, and below .54 when \(\gamma\ge.5\).
This gives the same conclusion. At eight with \(P>0\)
we must have \(P=.5\) from a simple on \(I_2(4)\).
Then \(s<1.04\), so \(g<.5\) and hence \(g=0\).
This forces \(\tau=L_0/r_3<.52\) and \(s<.44\),
but \(g'=sr_2-1/(4(1-1/\sqrt2))<0\). Thus \(P=0\).

If \(g=0\), the coefficient of \(1-Q\) in
\((g')^2\) is \(r_2^2 L_0^2/(A^2-1)\), between
.418 and .425 at seven, .34 and .36 at eight.
At seven the product for \(Q=5/12\) is **below** \(1/4\),
as it also is in all other cases of positive \(Q\).
At \(Q=0\) it is in the gap between \(1/4\) and \(1/2\).

It remains to treat \(g=.5\). Then
\[
       s=\frac{r_3/2+L_0\sqrt{.25+(r_3^2-L_0^2)(1-Q)}}
                    {r_3^2-L_0^2}.
\]
At seven any positive \(Q\) requires \(\tau>.955\).
At eight this happens with the cap .825 for \(Q\ge2/3\).
For \(Q=5/12\) at eight one has \(1.07<s<1.10\).
The weight at 4 is \(\sqrt{(s^2+1-Q)/(12/7)}\)
minus \(5/12\) or \(1/12\). The root is between
1.008 and 1.016 by the formula for \(s\) with
\(1.472<A<1.473\), so these
are in gaps.

Thus \(Q=0\) and \(d'=s q'-\sqrt{1+s^2}W_4\). At
seven \(2.78<s<2.84\), at eight \(1.19<s<1.22\).
In both cases \(g'=sr_2>1\). The timelike
\(d'+n_2/g'\) satisfies all original wall inequalities.
Adding \(n_2/g'\) subtracts \(2-1/(g')^2\) from
the squared norm of the uncentered spatial part,
since its previous product with \(n_2\) was \(g'\).
Consequently after division by \(s\),
\[
 C-\sqrt{\tfrac12\left(C^2-1+3Z^2/7+
     \frac{2 Z\sqrt{30/7}}{\tau\sqrt{42}}+
     \frac{52}{42\tau^2}-\frac{2-1/(g')^2}{s^2}\right)}
        \le \frac{\sqrt{1-1/(g')^2}}s .                    \tag{53}
\]
At seven use \(1.58<g'<1.63,\ \tau>.94\) and
at eight \(1.16<g'<1.20,\ \tau>.765\).
At the indicated lower endpoints of \(C\), the left
sides exceed .29 and .46 respectively and increase
thereafter, while the right sides are below .285 and .46.
For the latter upper bound use \(g'=sr_2\), so that
the right side increases with \(s\) for \(g'<\sqrt2\).
This excludes the two remaining first ties. Together
with the terminal-five argument the first two opposites
in the light orientation of \(A_9\) are **distinct**.

## The distinct first pair of \(A_9\)

The reductions in *The remaining distinct pair at the
light end* apply, in particular actual orthogonality.
The elementary projection formula (41) is rank independent.
Here \(D_2=3.2\), the early cost bound is
\(h_2\le160/9\), and (43) takes the form
\[
 C-1\le wy+\sqrt{(5/4)(.5-y^2)(C^2-1-w^2)},\qquad
              C\le(8+\sqrt{25-3w^2})/3                     \tag{54}
\]
whenever the product after clearing \(3,\ldots,9\) is
zero. A retained contact at \(k\ge3\) now adds
\((10-k)\delta/8\) to the effective weight at 2.

One additional observation replaces the use of \(5.4\)
in the quadrilateral test. If either endpoint cosine of
the \(2,3\) polygon is at least \(1/8\), the
[angle bound](compact_wall_prices.md#radius-and-polygon-corners)
rules out five sides even with the cap \(5/7\). With
\(z=\sqrt{2/7}, K=\sqrt{7/12}, r=\sqrt{(1+K)/(1-K)}\),
\[
       2\arctan(zr)+\arctan(z/r)+2\arctan z+z/16>\pi.
\]
For instance the first three arctangents individually
exceed \(.970,.192,.490\), and \(z/16>.033\). These
bounds follow from the alternating Taylor series, after
replacing \(\arctan(zr)\) by
\(\pi/4+\arctan((zr-1)/(zr+1))\).

### A contact from the second wall to 8 is impossible

It would have to be a simple, with no contact to 1.
There is then no attachment of the first wall. Write
\[
 c_1=H p-\alpha\omega_1-\epsilon\omega_2/2,\qquad
 c_2=S p-\beta\omega_2-\omega_8/2,\qquad \epsilon=0,1 .
\]
The elementary cycle and affine tests leave just five
or at least seven at 2, since \(\beta>0\) by the
native diagram test. At five the second-axis cosine is
\(\sqrt{12.8}(\beta+1/8)>3.3415\). The analogue of
(42), with \(1.6\) replacing \(18/11\), gives
\(x_1+x_2>.9289,\ F(n_2)>.1015\). But the \(H_4\)
on \(c_2,n_2,n_8,n_9\), with the
[dimension-five floor](compact_terminal_distances.md#leaving-a-coxeter-face-in-a-perpendicular-direction)
\(.448\), gives
\[
       \beta F(n_2)<\sqrt{.552(2/3-\beta^2)}<.082 .
\]

So \(\beta\ge\cos(\pi/7)\). Put \(s=2S\), where
\(S^2=3.2\beta^2+.8\beta-.2\). Formula (41) gives
\[
   a^2=\frac{s^2}{s^2-.8},\qquad
   \alpha=a\quad(\epsilon=0),\qquad
   \alpha=2a^2-1\quad(\epsilon=1).
\]
At the corner \(1+H^2+s^2\le169/9\) and
\(H^2\ge .8\) or \(H^2\ge3.2\), respectively.
Hence \(\beta<1.061\) and, if \(\epsilon=1\),
\(\beta<.98\).

The third wall differs from both by deletion 3.
The projected cosine at the second endpoint is
\(1/(2\sqrt2)\), from the common retained chain at
\(4,\ldots,9\). Hence the polygon has four sides.
Use the notation of (48) with these replacements:
\[
 \begin{split}
 q&=2k(7-k)\delta^2/7,\quad h^2=1-(2-j)u^2-q,\quad
 d=1-4u^2/3-q,\quad \eta=ju/\sqrt3,\\
 L&=\sqrt{2/7},\quad
 P=S/L,\quad e=\beta/(L\sqrt{.75}),\quad
 v=e^2-1,\quad D=\sqrt{4.2}(2\beta/3+1/7)/L .
 \end{split}
\]
The contact positions are \(j=1,2\) and \(3+k\),
\(1\le k\le6\). The projected product \(G<.657\)
by (16), hence the actual product vanishes since a
positive one would give \(G\ge.5/L\). Now
\[
 G=\frac{\delta\min(k,5)(7-\max(k,5))}{7 L h},\qquad
 Y=e\eta+Gh,\quad R=\sqrt{Y^2+vd},\quad
 T=(PY+DR)/v,\quad B=(DY+PR)/v.
\]
In particular \(A=B/\sqrt{4.2}-ju/3-(7-k)\delta/7\)
and \(T^2\le35d\). The two quantities \(T,B\)
decrease with \(\beta\), exactly as in (48).

A positive \(\delta\) can only be a simple at \(k=1\)
by \(G<.657\). With no left contact or \(j=1,u=.5\)
we already have \(A<.5\) at \(\beta=.9\), impossible
even at zero since the surviving weights are simple.
At \(j=2,u=.5\), substitution at \(1.061\) gives
\(T>2.84\). But \(G=1/(2\sqrt2)\), \(P>3.29\),
\(h=\sqrt{4/7}\), so
\[
                 1+P^2+(T/h+GP)^2/(1-G^2)>36 ,
\]
impossible at the projected intersection. Larger left
weights fail \(d>0\) in the presence of the simple.

This leaves \(\delta=0\). For the negative product \(m\)
with \(c_1\), put
\[
 M=\frac{\sqrt{4.2}(2+2\beta)}{21 LS\sqrt v},\qquad
 w=\frac1{3v}.
\]
By the same elimination as in (49),(51),
\[
 m=(\alpha+\epsilon)J+\epsilon u\,{\bf1}_{j=1},\qquad
 J=\begin{cases}
 M&u=0,\\
 M\sqrt{1-u^2+wu^2}+u(w-1)&j=1,\\
 M\sqrt{1+4wu^2}+2u w&j=2 .
 \end{cases}                                                \tag{55}
\]
For instance \(HS=(\alpha+\epsilon)(1.6\beta+.2)\)
and the \(U_3\) coefficient of the first wall is
\(\sqrt{4.2}(\alpha+\epsilon)/3\). Its residual product
with the left contact is \(2(3-j)\alpha u/3+j\epsilon u/3\).

For clarity the endpoint bounds used here are as follows.
All of \(M,w,a\) decrease in \(\beta\).

* At \(u=0,\epsilon=0\), \(0<m<.25\).
  At \(u=0,\epsilon=1\), the seven gives
  \(.501<m<.506\), the eight and above \(0<m<.49\).
* For \(j=1\), \(J<0\) always. For \(\epsilon=1\)
  and \(u=.5\) the seven gives \(0<m<.01\). Indeed
  \(.235<M<.236,\ .119<w<.120,\ 1.068<a^2<1.069\)
  there, giving \(m>.001\).
  From \(\beta=.9238\) on one has \(J<-.24\);
  with \(a^2>1.05\) this gives \(m<0\).
  The two larger \(u\)'s give \(m<0\) already by
  \(M<.237,\ w<.121\) and the same lower bound on \(a^2\).
* For \(j=2\) the five fails the height cap at 3,
  even at \(\beta=1.061\). With \(\epsilon=1\)
  the double fails it even at \(\beta=.98\).
  At \(\epsilon=0\), \(0<m<.46\) for the double
  and the simple. Finally for \(\epsilon=1,u=.5\)
  we have \(.60<m<.81\) at all allowed values.
  Indeed use \(M>.20,\ w>.095\) at .98 and the
  upper endpoints above. Thus the only possible product
  is at least \(1/\sqrt2\). But the projection of \(p\)
  off the three walls after clearing \(4,\ldots,9\)
  would have squared cosine
  \(1+H^2+P^2+(T+mH)^2/(1-m^2)>36\),
  since \(T>2.6,\ H>\sqrt{3.2}\), and \(P>3.29\).

This excludes the contact to 8. For the close gaps
one may take \(.900968<\cos(\pi/7)<.900970\).

### Other near contacts and the case of two attachments

In \(A_9\) a simple second-wall attachment at 4 already
costs \(3/4\). The native weight \(\beta\) at 2 is at
least a five by the cycle and star tests. Thus the second
axial cosine exceeds 4.23. Even with projection onto just
the first two axes this is impossible, since the first
normalized height exceeds \(\sqrt{.88}\) and
\[
      .88+12.8(\cos(\pi/5)+3/8)^2>169/9 .
\]
Indeed if the first wall attaches as well its normalized
height exceeds one. Otherwise its weight at 1 satisfies
\(\alpha^2\ge s^2/(s^2-.8)\) by (41), where \(s^2\le160/9\)
is the squared second height. Thus the first squared
height is at least \(1.8\alpha^2-1>.88\).
The second-wall normalized height used in the
corner bound has square \(12.8(\beta+3/8)^2-1\)
and the product \(G\) is nonnegative. A double at 3
or 9 has retained cost \(7/8\). At 3 use the second
cosine already at \(\beta=.5\), or the affine star if
zero. At 9 use the affine path at \(\beta=.5\),
the star at a double and the cosine at a five and
above. A zero fails the norm there.

Suppose the second wall touches 3 with a simple bond.
Extra weight \(u_1\) at 1 is impossible since the
second cosine would be
\(\sqrt{3.2}(\beta+u_1/2+7/16)/\sqrt{9/16-u_1^2}\).
At \(u_1=1/\sqrt2\) use even \(\beta=0\) and at
\(u_1=.5\) the cycle requires \(\beta\ge1/\sqrt2\).
Hence again \(b=0\), and
\[
      c_2=S p-\beta\omega_2-\omega_3/2,\qquad
      S^2=3.2\beta^2+2.8\beta+.05,\qquad
      s=S/.75>2.53 .
\]
Here \(\beta\ge1/\sqrt2\) by the native tests.
At five, projecting off \(n_1,n_2\) as in the analogous
\(A_{10}\) argument gives
\[
   S-\sqrt3(.5+2\beta/3)
        \le\sqrt{.552(1-4\beta^2/3)},
\]
impossible. Six gives the affine path. At seven and
above the same comparison on \(c_2+\beta n_2\) gives
the lower bound \(S-\sqrt{1.5\beta^2+2\beta+.75}\).
It exceeds \(\sqrt{.393(1-\beta^2)}\) for finite
labels and \(\sqrt{\beta^2-1}\) up to 1.10, by the
same monotonicities as before. We used \(b_6=.448\)
and \(b_7=.607\) from the terminal distance note.

If both walls touch the retained chain the second
must touch 3. For a first-wall attachment to 8 use
\(e=2\alpha,\ D=\sqrt{.8}(e+.5),\ G=1/3\)
in (41). Already at \(\alpha=\cos(\pi/5)\) this
gives \(s<2.1\). For an attachment to 9 use
\(e=4\alpha/3,\ D=\sqrt{.8}(e+1/6),\ G=1/9\).
At \(\alpha=\cos(\pi/7)\) this gives \(s<2.3\),
again impossible there and above by monotonicity.
Thus the only double attachment to check has
\[
   \alpha=\cos(\pi/5),\quad
   c_1=H p-\alpha\omega_1-\omega_9/2,\quad
   1.152<\beta<1.156,
\]
using \(\beta=.75\sqrt{1+s^2}/\sqrt{3.2}-7/16\)
from (41).

### A dotted second weight with the simple contact to 3

We exclude every case \(\beta>1.10\), including that
last double attachment. Write
\[
    c_1=Hp-\alpha\omega_1-\epsilon\omega_2/2-\xi\omega_9/2,
    \quad \epsilon,\xi\in\{0,1\},\quad \epsilon+\xi\le1.
\]
For \(\xi=0\), use \(a^2=s^2/(s^2-.8)\) again, with
\(\alpha=a\) or \(2a^2-1\) according as \(\epsilon=0,1\).
The corner bound \(1+H^2+s^2\le169/9\) gives
\(\beta<1.341\) and with \(\epsilon=1\) even
\(\beta<1.19\). For the latter first use \(H^2>3.2\)
to get \(s^2<14.58\), then \(\alpha>1.116\) and
\(H^2=1.8\alpha^2+1.6\alpha-.2>3.82\).

The third wall differs from both earlier ones. The
endpoint cosine at 2 of the \(2,3\) polygon is
\(.5/\sqrt{4/7}\), so it is a quadrilateral.
Keep \(q,h,d,\eta\) for the third wall as for (55),
with \(k\) indexing the six retained positions.
Now use
\[
       P=S,\quad e=\beta/\sqrt{.75},\quad v=e^2-1,\quad
       D=\sqrt{4.2}(.5+2\beta/3).
\]
With \(l=-c_2\cdot c_3\) the actual negative product,
one has \(G=l/h\) since \(c_2\) was unchanged.
If \(l>0\), (41) in this plane gives
\[
  T/h\ge(.5P+D\sqrt{.25+v})/v>3.70,
\]
substituting \(\beta=1.341\) for the lower bound as
the ratios \(P/\sqrt v,D/\sqrt v\) decrease. This
already gives \(1+P^2+(T/h+GP)^2/(1-G^2)>36\).
Thus \(l=0\), and
\[
      Y=e\eta,\quad R=\sqrt{Y^2+vd},\qquad
      T=(P Y+D R)/v,\quad B=(D Y+P R)/v .                \tag{56}
\]
Again both decrease with \(\beta\).

For \(\xi=0\) identity (55) holds exactly with
\[
                  M=\frac{\sqrt{4.2}(\beta+1)}{3P\sqrt v},
                \qquad w=1/(3v),
\]
and with \(1\) replaced by \(1-q\) inside each
square root of \(J\). For \(u=0\) thus take
\(J=M\sqrt{1-q}\). For \(\xi=1\), make the same
changes and put
\[
     M=\frac{HD-\sqrt{4.2}(\alpha/3+1/14)P}{\alpha\sqrt v}.
\]
In this latter case \(m=\alpha J-k\delta/7\).
These formulas follow again by substituting (56)
in the product with \(c_1\); the only right correction
for \(\xi=1\) is that of the last dual of the \(A_6\).

### Third walls for the double attachment

With \(\xi=1\), (56) and \(T\le\sqrt{35d}\) exclude
\(j=2\) even at the simple, and \(j=1\) for a double
or higher. Indeed the first two tests have the same
ratio \(T/\sqrt d\) at the limiting weights, and it
exceeds six by substitution at 1.156. For \(j=1\)
simple, a right contact requires \(q=3/7\), also
giving \(T>\sqrt{35d}\). With no right contact
\(0<m<.25\). With no left contact at all use
\[
    .43<\alpha M<.46,\qquad
    m=\alpha M\sqrt{1-q}-k\delta/7 .
\]
This last expression is negative or strictly between
zero and .5 for every allowed right contact, including
none. Here one can check the stated interval on \(\alpha M\)
using \(H=\sqrt{1.8\alpha^2+.2\alpha-.55}\) and
the tighter \(1.153<\beta<1.155\) from (41).
This proves that both attachments cannot occur together.

### Third walls for the single attachment to 3 with dotted weight

Now take \(\xi=0,\ 1.10<\beta<1.341\), using
\(\beta<1.19\) if \(\epsilon=1\). We use (56) and
(55) with the changes just stated. In particular
\[
  a^2=P^2/(P^2-.45),\qquad
  w=1/(4\beta^2-3),\qquad
  M=\frac{\sqrt{1.4}(\beta+1)}{P\sqrt{4\beta^2-3}}.
\]
The quantities \(a,w,M\) decrease. Also \(T/\sqrt d\)
increases with \(\eta/\sqrt d\) at fixed \(\beta\).

First suppose \(u>0\). For \(j=2\) even the simple
with no right contact has \(T>\sqrt{35d}\) at
\(\beta=1.31\). The same ratio \(\eta/\sqrt d\)
occurs at \(j=1\) with a double and no right contact.
Larger ratios in these two cases have
\(\eta/\sqrt d>1.17\), violating the height cap even
at \(1.341\). Thus in the two cases under consideration
\(\epsilon=0,\ \beta>1.31\). For \(j=2\),
\(.73<m<.80\) by substitution of the endpoints
\(1.341,1.31\). For \(j=1\) with a double,
\(J<0\) already at 1.31. Both are impossible.

It remains to take \(j=1,\ u=.5\).
If there is a right contact, \(q=3/7\) and the
height test fails even at \(1.19\), so again
\(\epsilon=0\). In that case \(m<.5\) even at
\(1.10\), so
\[
      M\sqrt{9/28+w/4}=(1-w)/2 .
\]
Substituting \(1.226,1.228\) puts \(\beta\) between
these two values. At \(k=1\), (56) gives
\(.82<B/\sqrt{4.2}-1/6-3/7<.85\), a gap for \(A\).

At \(k=6\) the correction is only \(1/14\), giving
\(1.18<A<1.20,\ 2.86<T<2.90\).
The three walls are mutually orthogonal and the
vertex \(Q=Cp-V\) on them and \(4,\ldots,9\)
has two singletons and the chain \(4,\ldots,9,c_3\).
Put \(c'_3=(c_3+\omega^{(6)}_6/2)/\sqrt{4/7}\),
where the duals are on \(4,\ldots,9\).
Then \(C^2=1+H^2+P^2+7T^2/4>4.94^2\).
In the new chain the first unit dual is
\[
      U=\lambda W+c'_3/7,\qquad
      W=\omega^{(6)}_1/\sqrt{12/7},\qquad
      \lambda=\sqrt{48}/7 .
\]
Write \(r_i=-Q\cdot n_i\) and \(Z=V\cdot U_3\).
Pairing with \(c_1,c'_3\) gives
\[
 \frac ZC=\frac{T-H/(2\alpha)}{B-\sqrt{4.2}/6}<.94 .
\]
Indeed \(H/(2\alpha)>.46,\ B=\sqrt{T^2+5/21}\)
and the quotient increases with \(T\).
Suppose the first edge in the new chain permits
displacement \(\tau=.77\). Write
\(Q-\tau c'_3/7=C_*p-V_*\). Then
\(C_*=C-\tau T/(2\sqrt7)>4.51\) and
\(0<Z_*=V_*\cdot U_3=Z-\tau B/(2\sqrt7)<.94 C_*\).
The comparison on \(Q-\tau U\), uncentered in
four coordinates, requires
\[
 2(C_*-\sqrt{1-\tau^2})^2\le C_*^2-1+\tau^2/49+
 \tfrac37 Z_*^2+2\tau\lambda Z_*\sqrt{30/7}/\sqrt{42}
                  +52\tau^2\lambda^2/42 .
\]
This fails at \(C_*=4.51,\ Z_*=.94 C_*\),
and the difference increases with \(C_*\) at
this ratio.

Let the actual opposite have height \(s\), weights
\(\gamma_i\) at \(c_i\) for \(i=1,2\), and possible
weight \(\delta\) at position \(j\) of the retained
\(A_6=(5,\ldots,9,c_3)\). Write
\[
 E=1-\gamma_1^2-\gamma_2^2-2j(7-j)\delta^2/7>0 .
\]
We have \(s<1.207\sqrt E\) by the displacement bound.
Neither \(n_1\) nor \(n_2\) can be this opposite,
since \(\alpha,\beta>1\). Their negative products
with it are
\[
 g_1=r_1 s-\alpha\gamma_1-\frac{\sqrt{s^2+E}}{8\sqrt{7/4}}
                        -\frac{j\delta}{7},\qquad
 g_2=r_2 s-\beta\gamma_2 ,
\]
where \(r_1^2=\alpha^2-9/16,\ r_2^2=\beta^2-1\).
Here \(n_1\) has a simple bond at the last position
of the new chain. Substitution gives
\(.702<r_1<.705,\ .709<r_2<.714\).

If \(\gamma_2>0\), then \(\gamma_2=.5,\ g_2=0\)
and \(s=\beta/(2r_2)\in(.860,.865)\), forcing
\(\gamma_1=\delta=0\). This gives \(.48<g_1<.50\).
Otherwise \(g_2=.5,1/\sqrt2,\cos(\pi/5)\).
A positive \(\gamma_1\) would require \(g_2\ge1/\sqrt2\)
by \(g_1\ge0\), thus \(\gamma_1=.5,\ \delta=0\)
and \(g_2=1/\sqrt2\). But \(.04<g_1<.09\).
A positive \(\delta\) instead requires \(g_2=.5\)
and \(\delta=.5,\ j=1,6\). Then \(g_1\) lies in
\((.30,.35)\) or is negative. With no extra weights,
the three possibilities for \(g_2\) give respectively
\(.36<g_1<.40,\ .54<g_1<.58,\ .64<g_1<.69\).
All are forbidden.

Without a right contact, \(0<J<.43\), by substitution
at \(1.341,1.10\). Thus \(\epsilon=0\) fails the
product gap. With \(\epsilon=1\) we have
\(.92<m<1.42,\ H>1.96,\ T>3.81\), using
\(1.19,1.10\). Below one, projection off \(c_1,c_3\)
gives squared cosine \(1+H^2+(T+mH)^2/(1-m^2)>36\).
Above one the feasible unit vector
\((c_1+m c_3)/\sqrt{m^2-1}\) has cosine greater than
six. Equality gives a forbidden null vector.

For \(u=0\) project the third wall off \(4,\dots,9\)
and normalize, giving
\[
      c'_3=T_0p-\sqrt{1+T_0^2}U_3,\qquad
      T_0=D/\sqrt v,\qquad
      m_0=-c'_3\cdot c_1=(\alpha+\epsilon)M .
\]
In particular \(m=m_0\sqrt{1-q}\).
All positive combinations of the projected normals
used below have nonpositive product with every other
actual wall, since the projections add nonnegative
combinations of the retained normals. In each construction
the products with the participating walls are zero or
negative by the displayed Gram entries.

If \(\epsilon=1\), then \(m_0>1\) and
\[
          (H+m_0 T_0)/\sqrt{m_0^2-1}>6 ,
\]
again impossible. Indeed \(H>1.96\), and upper bounds
on \(m_0\) and lower bounds on \(T_0\) on the successive
intervals cut out by \(1.10,1.12,1.14,1.19\) are
\((1.48,3.11),(1.41,3),(1.35,2.80)\).

Finally let \(\epsilon=0\). Then
\[
 m_0^2=\frac{1.4(\beta+1)^2}{(P^2-.45)(4\beta^2-3)}
       <.72^2 .
\]
The three walls \(c_1,c_2,c'_3\) have just one nonzero
negative product, \(m_0\) between the first and third.
The projected vertex \(Q=Cp-V\) on them satisfies
\[
 C^2=1+H^2+P^2+(T_0+m_0H)^2/(1-m_0^2),\qquad
 V\cdot U_3=Ct,\qquad t=T_0/\sqrt{1+T_0^2}.
\]
For \(m=1/\sqrt2\), necessarily \(q=0,\ \beta<1.11\),
so \(T_0>3.16,\ H>.94,\ P^2>7\) and \(C>6\).
For \(m=.5\) only \(q=0,3/7\) are possible.
At \(q=3/7\) we have \(m_0=\sqrt7/4\),
\(1.13<\beta<1.132,\ 3.04<T_0<3.08,\ H>.95\)
and \(C>5.75\). But uncentering in the first three
coordinates gives
\[
 F(Q)\ \ge\ C-\sqrt{(C^2-1+3C^2t^2/7)/2}>1
\]
already at \(C=5.75,\ t^2=.905\).

### A moved vertex with two separated old walls

We are left with \(q=0,\ m=.5,\ \epsilon=0\). The same
equation for \(m_0^2\) gives \(1.271<\beta<1.272\).
Thus \(C>4.78,\ t^2<.87,\ 1.026<\alpha<1.028\).
The components at \(Q\) are \(A_2=(c_1,c_3)\),
the singleton \(c_2\), and \(A_6=(n_4,\dots,n_9)\).
In the first two components respectively the old
\(n_1,n_2\) have just one contact each, of weights
\(\alpha,\beta\) at \(c_1,c_2\), respectively.
Hence their heights satisfy
\[
 R_1=\sqrt{4\alpha^2/3-1}\in(.635,.640),\qquad
 R_2=\sqrt{\beta^2-1}\in(.784,.787).
\]

The first unit dual \(U\) of \(A_6\) uncenters to
\(1/\sqrt{42}\) on the first three coordinates and
\(7/\sqrt{42}\) at 4. If its edge has tangent at least
\(\tau=.73\), the point \((Q-\tau U)/\sqrt{1-\tau^2}\)
requires
\[
 C\le\sqrt{1-\tau^2}+
  \sqrt{\tfrac12\left(C^2-1+\tfrac37 C^2t^2+
        \frac{2\tau Ct\sqrt{30/7}}{\sqrt{42}}+
                           \frac{52}{42}\tau^2\right)} .
\]
This fails at \(C=4.78,\ t^2=.87\) and thereafter
by monotonicity in \(C\). Thus the actual opposite \(d\)
has height \(s<1.069\sqrt{1-W}\) at \(Q\), where \(W\)
is its cost on \(A_2\) and the singleton.
The wall differs from \(n_1,n_2\) since neither can
cut this edge. Write \(\eta,\xi,\gamma\) for its contacts
to \(c_1,c_3,c_2\). At most one of \(\eta,\xi\) is
positive and
\[
 W=\gamma^2+4(\eta^2+\xi^2)/3,\qquad
 -n_1\cdot d=R_1s-\alpha(4\eta+2\xi)/3,\quad
 -n_2\cdot d=R_2s-\beta\gamma .
\]
If \(\gamma>0\), the second test gives \(s>.807\),
so \(W<.44\). This forces \(\gamma=.5,\ \eta=\xi=0\).
The second product must then vanish, giving
\(.807<s<.812\). The first product lies in \((.51,.52)\).

If \(\gamma=0\) and \(W>0\), then \(s<.874\) and
\(R_2s=.5\). Thus \(.40<R_1s<.41\). The subtraction
in the first test is either below .35 or above .48,
both impossible. Finally at \(W=0\), \(R_1s<.685\)
forces \(R_1s=.5\), giving \(R_2s\in(.60,.63)\).
This finishes the dotted case at the attachment to 3.

### The double at 2 with the simple attachment to 3

At the double, \(S^2=1.65+1.4\sqrt2\), deletion 3
costs \(2/3\) and the two directions tie. In (41) and
the subsequent notation
\[
       a^2=S^2/(S^2-.45).
\]
If \(\epsilon=1,\ \alpha=2a^2-1\), then \(H>2.19\).
At the corner on the first and third directions,
clearing 2 and the right chain gives normalized heights
\(H/\sqrt{.75},\ S/\sqrt{.5}\), with negative product
\(1/\sqrt3\). Hence the corner cosine \(C_0\) exceeds
5.76 by the two-wall formula. Its spatial product with
\(U_3\) is \(C_0 t_3,\ t_3^2=3S^2/(1+3S^2)<.916\).
Again \(C_0-\sqrt{(C_0^2-1+3C_0^2t_3^2/7)/2}>1\),
a contradiction. Consequently \(\alpha=a\) and
\(\epsilon=0\).

We give a partial reduction at this double. Use the same
motion through direction 3 as for \(A_{10}\), replacing
the retained \(A_7\) by \(A_6\). The constants become
\[
 \begin{split}
 q&=Cp-TU_3,\quad T=\sqrt3 S,\quad C=\sqrt{1+T^2},\\
 r&=T/\sqrt{4.2},\quad R=\sqrt{2\alpha^2-1},\quad
 L=\sqrt{3/7},\quad k=T\sqrt{10/21},\\
 \lambda&=\sqrt{1+y^2},\qquad A=ky+\lambda/\sqrt{42},
        \qquad B=7\lambda/\sqrt{42}.
 \end{split}
\]
Here \(C>3.448,\ 1.610<r<1.611,\ 1.132<R<1.134,\)
\(2.277<k<2.278,\ 1.068<\alpha<1.069\).
Write \(U\) for the first dual direction in the \(A_6\),
and \(d\) for the corresponding actual opposite at \(q\).
Its tangent is \(y/\lambda\). Formula (52) at
\(Z=T,\ \tau=.918\) fails, so \(y<2.32\).

Let \(P,Q\) be the costs of the contacts of \(d\) to the
\(B_3\) and the retained \(A_5\), respectively, and
\(s=y\sqrt{1-P-Q}\). As in the rank-ten argument the
only positive \(P\)'s are \(3/4\) from a simple to \(c_2\)
and \(1/2\) from a simple to \(n_1\). The former gives
\[
       -d\cdot n_3=rs-L\sqrt{1-P-Q+s^2}-(3+2\sqrt2)/4<0
\]
by \(s<1.16\). In the latter case
\(-d\cdot c_1=Rs-\alpha<.80\) so
\(s=(\alpha+j)/R\) for \(j=0,.5,1/\sqrt2\).
No positive \(Q\) is possible since then
\(s<2.32\sqrt{1/2-5/12}<.68\).
Now \(rs-L\sqrt{.5+s^2}-(2+\sqrt2)/4\)
is respectively negative, between .34 and .38,
or between .52 and .56. This proves \(P=0\).

After clearing the \(A_5\) write
\[
 \begin{split}
 D&=yq-\lambda U,\qquad
 g=-D\cdot n_3=ry-L\lambda,\qquad
 \ell=-d\cdot c_1=Ry\sqrt{1-Q},\\
 N(y,u)&=Cy-\sqrt{\left(2A^2+(A-u/\sqrt2)^2+
                                      (B+u/\sqrt2)^2\right)/2}.
 \end{split}
\]
Again \(F(D+u n_3)\ge N(y,u)\). The actual product
with \(n_3\) is \(g\sqrt{1-Q}\). For convenience,
\[
  y=(rg+L\sqrt{g^2+r^2-L^2})/(r^2-L^2),\qquad
  Q\in\{0,5/12,2/3,3/4,5/6\}.
\]

We claim \(g>1\). At \(g=0\),
\(.253<R^2y^2<.256\), making \(\ell\) impossible.
For \(0<g<1,\ Q>0\), the actual contact spectrum
leaves the following possibilities.

* Actual weight .5 and \(Q=5/12\) or \(2/3\).
  The corresponding \(\ell\)'s lie in \((.83,.86)\)
  and \((.74,.79)\).
* Actual double and \(Q=5/12\). Then
  \(g=\sqrt{6/7}\) and \(1.213<y<1.22\).
  The weight at 4 is \(7\lambda/12-5/12\) or
  \(7\lambda/12-1/12\), strictly between .5 and
  \(1/\sqrt2\) or between \(\cos(\pi/5)\) and
  \(\sqrt3/2\), respectively.

For \(Q=0,\ g=.5\), one obtains \(.840<y<.844\)
and \(.95<\ell<.96\). This requires
\(F(D+\ell c_1)<\sqrt{.393(1-\ell^2)}<.20\).
But the light bound gives
\[
 F(D+u c_1)\ \ge\
 Cy+uH-\sqrt{((A+\sqrt2\alpha u)^2+2A^2+B^2)/2},            \tag{57}
\]
above .39 for \(u=\ell\). For \(g=1/\sqrt2\),
\(1.019<y<1.021,\ 1.153<\ell<1.158\).
Take \(u=1/\ell\) in (57). It gives a value above
.506, but the feasible timelike comparison gives at
most \(\sqrt{1-1/\ell^2}<.505\).

At \(g=\cos(\pi/5)\) the \(H_4\) with the first three
old normals gives
\[
        Cy-(3A+B)/\sqrt8
              \le\sqrt{.552(1-3g^2/2)}<.101 .
\]
Here clearing those old normals averages four uncentered
coordinates. The left side exceeds .30 since \(y>1.10\).
Six gives the affine path through \(n_2\).
At finite labels seven and above, \(y>1.18\) and
\(N(y,0)>.29\), exceeding \(\sqrt{.393(1-g^2)}\).
For these last two lower bounds use concavity and the
upper endpoint 2.32. The case \(g=1\) gives a feasible
null vector.

In fact \(y>1.39\). For \(1.26\le y\le1.39\) and
\(g>1\), the feasible negative-square comparison on
\(n_3+gD\) gives
\[
 N(y,.88)\le F(D+n_3/g)\le\sqrt{1-1/g^2}.
\]
Yet \(N(y,.88)>.455+.7(y-1.39)\) by concavity and
the two endpoints. The right side is below
\(.451+.95(y-1.39)\) by \(g(1.39)<1.12,\ g'>.95\)
and differentiation. For smaller \(y\) one has \(g<1\).
If \(Q=0\), the [wall height bound](compact_marked_wall.md)
further gives \(y<1.8\), since \(N(y,0)>.55\) at
1.8 and 2.32.

## A finite pure second weight in \(A_9\) with both walls detached

We return to the case with no attachment to the retained
chain from either of the first two opposites. The first
quadrilateral gives
\[
 c_1=Hp-\alpha\omega_1,\qquad c_2=Sp-\beta\omega_2,\qquad
 S^2=3.2\beta^2-1,\quad
 H^2=\frac{4/9}{f-4/9},\quad f=1-\frac1{3.2\beta^2}.
\]
We claim that **\(\beta\) must be dotted**.

For finite \(\beta\), label three fails the norm test,
four gives the affine star and six gives an affine path.
For five the same projection as in (17), now using the
dimension-five floor from the terminal distance argument,
requires
\[
          S-\sqrt{5/4}\,\beta\le\sqrt{.552(1-1.5\beta^2)},
\]
which fails. At ten and above
\(S-\sqrt{1.5}\,\beta>\sqrt{.393(1-\beta^2)}\),
contrary to the \(I_2\) comparison. This last test
excludes the full interval up to one by monotonicity.

### A corner containing \(I_2\)

For labels \(7,8,9\), use the vertex \(q=Cp-V\) on
\(n_2,c_2,c_1,n_4,\ldots,n_9\). These give three
orthogonal components \(I_2,\{c_1\},A_6\).
Write \(r_i=-q\cdot n_i\), \(Z=V\cdot U_3\), and
\(J=1/(4(1-\beta^2))\). Then
\[
 \begin{split}
 C^2&=1+H^2+4JS^2,\quad
 r_3^2=J-4/7,\quad r_1r_3=J,\\
 Z&=(1.4r_1+4.2r_3)/\sqrt{4.2}.
 \end{split}
\]
The identities on the two old normals follow at once
by pairing their spatial projections in the tangent
space at \(q\). Their only common support is the dihedral,
where each has contact \(1/2\) at \(n_2\).

Let \(d\) close the first direction of \(A_6\), with
tangent \(\tau\). The following intervals and upper
bounds use the displayed formulas. For \(\tau\)
use (52) at the listed endpoint.

| label at 2 | \(C\) | upper \(Z\) | upper \(\tau\) |
|---|---|---|---|
| 7 | \((3.476,3.479)\) | 2.829 | .90 |
| 8 | \((3.89,3.90)\) | 3.29 | .85 |
| 9 | \((4.33,4.35)\) | 3.74 | .77 |

The new wall is perpendicular to the dihedral,
since there is no spherical extension. Thus it differs
from both \(n_1,n_3\). Write \(\delta=-d\cdot c_1\)
and \(Q\) for its cost on the retained \(A_5\). Set
\(y=\tau/\sqrt{1-\tau^2}\), \(\lambda=\sqrt{1+y^2}\)
and \(a=\sqrt{1-Q-\delta^2}\). The two products are
\[
 -d\cdot n_3=a(r_3 y-\sqrt{3/7}\,\lambda),\qquad
 -d\cdot n_1=r_1ay-\alpha\delta .
\]
By the three bounds on \(\tau\), the first is below
.5, and so vanishes. In particular
\[
 y^2=\frac{3}{7(J-1)},\qquad
 \Gamma=\lambda\sqrt{7/12}
               =\sqrt{7/12+\frac1{4(J-1)}} .
\]

For clarity the remaining one-coordinate checks can
be made with these ranges, using
\(.900968<\cos(\pi/7)<.900970\) and
\(.93969<\cos(\pi/9)<.93970\).

| label | \(r_1y\) | \(\alpha\) | \(\Gamma\) |
|---|---|---|---|
| 7 | \((1.743,1.748)\) | \((1.413,1.417)\) | \((1.159,1.161)\) |
| 8 | \((1.244,1.250)\) | \((1.360,1.367)\) | \((.967,.969)\) |
| 9 | \((1.046,1.052)\) | \((1.329,1.339)\) | \((.895,.898)\) |

At \(\delta=.5,\ Q=0\) the second product is
between .79 and .808 at seven, and strictly between
zero and .5 otherwise. If \(\delta=.5,\ Q=5/12\)
it is strictly between zero and .5 at seven and eight,
and negative at nine. Higher \(Q\)'s give a negative
product. At \(\delta=1/\sqrt2\) only \(Q=0\) at
seven gives a nonnegative value, in \((.22,.25)\).
Larger \(\delta\)'s are impossible by sign. Hence
\(\delta=0\).

Now the weight on \(n_4\) must be one of
\[
 \Gamma,\quad
 \Gamma\sqrt{7/12}-\{1,5\}/12,\quad
 \Gamma/\sqrt3-\{1,2\}/6,\quad
 \Gamma/2-1/4,\quad
 \Gamma/\sqrt6-\{1,5\}\sqrt2/12.
\]
These follow by the retained \(A_5\) inverse as above.
All but the first are negative or in an open label gap,
including \(\Gamma/\sqrt3-1/6\in(.502,.505)\) at
seven. The first lies in a gap at eight and nine.
At seven we are left with \(Q=0\).

### A second motion at seven

Here \(1.142<y<1.144,\ 1.517<\lambda<1.52\).
At the next vertex \(q'=\lambda q-yU\), with \(U\)
the first unit dual of \(A_6\), the \(A_5\) is detached.
Project the old \(n_4\) off all the normals there
except \(n_5\). Its height is \(y\sqrt{7/12}\) and
the spatial coefficient on the first new unit dual
is \(\sqrt{5/12}\). Thus this projection is timelike,
and it is feasible by the positive combination argument.
We may take \(\rho=.73<\sqrt{5/7}/y\) in that direction.

It is useful to keep the exact cross term in uncentering.
Set \(b=y/\sqrt{42}+\rho/\sqrt{30}\).
The point reached would require
\[
 \begin{split}
 2(C\lambda-\sqrt{1-\rho^2})^2 &\le
 \lambda^2(C^2-1+3Z^2/7)+2\lambda b Z\sqrt{30/7}+3b^2\\
 &\quad +(7y/\sqrt{42}+\rho/\sqrt{30})^2+
                   36\rho^2/30 .
 \end{split}
\]
Indeed the sum of the first three coefficients in
\(V^\sharp\) is \(Z\sqrt{30/7}\). The first motion
adds \(y/\sqrt{42}\) on these coordinates and
\(7y/\sqrt{42}\) at 4, and the second adds
\(\rho/\sqrt{30}\) on 1 through 4 and \(6\rho/\sqrt{30}\)
at 5. The left side exceeds 42 and the right side
is below 41.95 using the intervals above.
This proves the claim.

## The detached pair with both weights dotted in \(A_9\)

Keep the notation \(H,S,\alpha,\beta,f\) from the preceding
case. Write \(P=4/9,\ K=\sqrt{7/12},\ a=\sqrt f\).
We have
\[
 H>1,\qquad 1.57<S<2.72,\qquad .713<f<.881 .
\]
Indeed the other corner of the first quadrilateral has
\(1+H^2+S^2<3.06^2\), and \(H^2=P/(f-P)\) first gives
\(H^2>4/5\), then \(f<.884\), then the stated bounds
from above. For the lower bounds take \(c_2+\beta n_2\)
as in (17). It gives
\(\sqrt{3.2-1/\beta^2}\le\sqrt{3/2}+\sqrt{1-1/\beta^2}\),
so \(1-1/\beta^2\ge .7^2/6\).

### The third direction

As in (19) clear \(n_4,\ldots,n_9\) from the third
opposite and normalize to \(D=t p-R U_3-LW_j\).
It is distinct from both opposites since both are dotted.
The cost \(q_0\) on this right chain is zero or
\(2k(7-k)\delta^2/7<1\) from one weight \(\delta\) at
\(3+k\), hence one of \(0,3/7,5/7,6/7\).
Use \(u\) for the weight at \(j=1,2\), zero if absent.
Then
\[
 \begin{split}
  L&=\frac{2u}{\sqrt{3(1-q_0)}},\quad
  R=\sqrt{1+t^2-L^2},\quad t\le\sqrt{35(1-L^2)},\\
  A&=\sqrt{1-q_0}\,R/\sqrt{4.2}-ju/3-(7-k)\delta/7 .
 \end{split}                                                  \tag{58}
\]
Here \(A\) is the original weight at 3. If \(u>0\),
spherical replacement requires \(u=1/2,1/\sqrt2,\cos(\pi/5)\)
with \(q_0=0\), or \(u=1/2,\ q_0=3/7\). The height
bound is the cosine cap 6 on the third axis. In general
a feasible unit \(Cp-V\) on the first three duals must satisfy
\[
       2(C-1)^2\le C^2-1+\tfrac37(V\cdot U_3)^2 .              \tag{59}
\]
If it is on \(c_1\), then \(V\cdot U_1/|V|>\sqrt P/a>.71\).
Resolving \(U_3\) along \(U_1\) with product \(\sqrt P K\)
gives \(V\cdot U_3/|V|<.969\), whence \(C<5.70\).

Put \(d_j=(j/2)\sqrt{5/12}\), \(g=-c_2\cdot D\),
\(m=-c_1\cdot D\). Both are nonnegative and give actual
products after multiplying by \(\sqrt{1-q_0}\). The identities
\[
 \begin{split}
 g&=St-\sqrt{1+S^2}(KR+d_j L),\\
 m&=\frac{t+gS-\mathbf 1_{j=1}\sqrt{15/16}\,SL\sqrt{1+S^2}}{J},
 \qquad J=\tfrac12\sqrt{(5S^2-4)(1+S^2)}>2.60
 \end{split}                                                  \tag{60}
\]
follow by eliminating \(KR\) as in (20).
In particular \(t+gS\ge Jm\).

### The two products with the new wall

We first show \(g<1\). For \(g>1\) the feasible unit
\((c_2+gD)/\sqrt{g^2-1}\) has cosine at most 6,
so \(t<6\). Since \(K\sqrt{1+1/S^2}>.813\), we have
\(g/S<.187t-.066\). Indeed for \(L=0\) use
\(R-t>1/12.1\), and otherwise \(d_j L>.18\).
With \(h=1/(.187t-.066)\), this requires
\[
 t+h<6\sqrt{1-(h/2.72)^2}\le 6-3(h/2.72)^2.
\]
But \((1/h+.066)/.187+h+3(h/2.72)^2>6\) for \(h>0\),
by the tangent line at \(h=1.55\) with positive slope
and intercept greater than 6. A zero Schur complement
is impossible by compactness.

Suppose \(0<g<1\). The actual product gap gives \(g\ge.5\).
The spatial correlation \(b=(KR+d_j L)/\sqrt{1+t^2}\)
is at least \(K\). For \(L>0\), use
\((.939-K)t>.5/\sqrt{1+2.72^2}+.18\) to get \(t>2\),
so \(K L/(R+\sqrt{1+t^2})<d_j\).
Projection of \(p\) off \(c_2,D\) as in (16) gives
\[
  35\ \ge\ \frac{S^2+t^2+2gSt}{1-g^2}
       \ \ge\ \frac{2(K+g)}{(1-K)(1-g)}.
\]
Hence \(g<.657\), which requires \(q_0=0,\ g=.5\)
since \(.5/\sqrt{4/7}>.66\). We also have
\(St\ge(K+.5)/(1-K)>5.34\).

Here is a useful common exclusion for both \(g=.5\)
and \(g=0\). Write \(d=1-g^2\). If \(m^2>d\), clear
\(D,c_2\) from \(c_1\). The resulting timelike vector
\(c_1+(m/d)(D+g c_2)\) is feasible after normalization.
Its cosine is
\[
 C=\frac{dH+m(t+gS)}{\sqrt{d(m^2-d)}}
    \ge \frac{H+J}{z}+Jz\ge2\sqrt{J(H+J)}>6,\qquad
 z=\sqrt{m^2/d-1}.
\]
Thus \(m^2<d\). Projecting \(p\) off \(c_1,c_2,D\)
now gives a feasible corner \(q=Cp-V\), with
\[
 C^2=1+H^2+S^2+\frac{(t+mH+gS)^2}{1-m^2-g^2},
 \qquad C<5.70.                                              \tag{61}
\]

Continue with \(g=.5\). If \(m>0\) then \(m\ge.5\).
In (61) this gives
\(C^2>2+1.57^2+2(\sqrt{2(5.34)}+.5)^2>5.70^2\).
Thus \(m=0\), forcing \(j=1,\ u>0\), and
\[
      t=S\big(\sqrt{15/16}\,L\sqrt{1+S^2}-.5\big).
\]
This increases with \(S\) on the positive branch. At fixed
\(L\), the first expression in (60) increases with \(t\)
and \(S\) wherever it is nonnegative, by differentiation.

* At \(u=\cos(\pi/5)\) the bound in (58) gives \(t<2.12\).
  Even \(S=2.72,\ t=2.12\) gives \(g<.5\).
* At \(u=1/\sqrt2\), substitute \(S=2.25\) in the last
  formula and (60) to obtain \(g<.48\). Thus \(S>2.25\)
  and \(t>3.25\), making \(C^2>5.70^2\) in (61).
* At \(u=.5\) the same substitution at \(2.56,2.61\)
  gives \(.43<g<.48\) and \(.52<g<.57\), respectively.
  Thus \(2.56<S<2.61,\ 2.65<t<2.78,\ C>5.39\).
  The two equations \(q\cdot D=q\cdot c_1=0\) give
  \[
       \frac{V\cdot U_3}{C}
       =\frac{t-\sqrt{27/20}\,L\sqrt P/a}
                     {R-\sqrt{27/20}\,L\sqrt P K}<.905 .
  \]
  Indeed \(W_1=\sqrt{27/20}(U_1-\sqrt P K U_3)\).
  Use \(\sqrt P/a>.71\), after which the ratio increases
  in \(t\). This contradicts (59).

Consequently \(g=0\).


### Reduction at zero second product

At \(g=0\), formulas (58),(60) become
\[
 a=K\sqrt{1+(1-L^2)/t^2}+d_j L/t,\qquad
 m=\frac{\sqrt P\,t(1-a^2)-\mathbf1_{j=1}a\sqrt{5/12}\,L}
          {\sqrt{a^2-P}}.                                  \tag{62}
\]
As in (20), \(a\) decreases and \(m\) increases on its
nonnegative branch. Set \(T=\sqrt{35(1-L^2)}\).

For \(u=0\) we have
\[
 t^2=\frac{K^2}{f-K^2},\qquad
 m^2=\frac{P K^2(1-f)^2}{(f-P)(f-K^2)}.
\]
The second quantity decreases with \(f\) and \(0<m<.79\).
If there is a right contact the actual product gap forces
\(q_0=3/7,\ m=\sqrt7/4\), giving \(.731<f<.733\).
Then (58) gives \(A\in(.37,.41)\) or \((.73,.77)\).
Thus \(q_0=0\). At \(m=.5\) one obtains
\(4f^2-113f+84=0,\ .764<f<.765,\ 1<A^2<1.008\).
The timelike comparison on \(D+A n_3\) would require
\(t-\sqrt{5/2}\,A\le\sqrt{A^2-1}\), impossible.
It remains to use \(m=1/\sqrt2\), giving
\(52f^2+f-28=0,\ .724<f<.725\).

For \(u>0\), the first term of \(a\) at \(T\) is
\(\sqrt{3/5}\). A five already gives \(a>.939\)
for \(j=2\), and at \(j=1\) gives \(a>.916,\ T<2.12\),
so \(m<0\). A double gives \(T<3.416\) and
\(a>.851,\ m<.35\) for \(j=1\), or \(a>.928,\ 0<m<.5\)
for \(j=2\), by (62). Hence only \(j=1,\ m=0\)
survives the double.

For a simple with \(q_0=3/7\) we have \(T<3.82\).
At \(j=1\), using \(a>\sqrt{.713}\) in (62) gives
\(m<.63\), so \(m=0\) by the actual product gap.
At \(j=2\) that gap requires \(m\ge\sqrt7/4\).
This needs \(t>3.4\) by (62) at \(3.4\), contradicting
(61) since \(C^2>2+1.57^2+(3.4+.66)^2/(9/16)\).

For a simple with \(q_0=0\) any \(m\ge1/\sqrt2\)
requires \(t>3.05\) by (62) there for either \(j\).
Now (61) gives
\(C^2>2+1.57^2+2(3.05+1/\sqrt2)^2>5.70^2\).
The possibilities are therefore \(m=.5\), or \(m=0\)
when \(j=1\).

### The old normals at the corner

Use \(q=Cp-V\) of (61), and \(r_i=-q\cdot n_i\).
For \(m=0,\ j=1\), put \(u'=u/\sqrt{1-q_0}\) and
\(\zeta=R/\sqrt{4.2}-u'/3\). Decompose the tangent
space at \(q\) into the spans of \(c_1,c_2,D\)
and the right \(A_6\), all perpendicular. The old
\(n_1\) contacts \(c_1,D\), the old \(n_2\) only \(c_2\),
and \(n_3\) has weight \(\zeta\) on \(D\) and \(1/2\)
on \(n_4\). Thus
\[
 r_1r_2=r_2r_3=.5,\qquad
 r_3^2=r_1r_3=u'\zeta=\zeta^2-4/7 .
\]
In particular \(\zeta=(u'+\sqrt{(u')^2+16/7})/2\).
At \(q_0=3/7\) this gives \(\zeta\in(1.155,1.157)\)
and \(A\in(.44,.46)\) or \((.79,.808)\).
At \(q_0=0,\ u=.5\) we get \(1.046<A<1.047\).
The point from \(n_3+A D\) would require
\[
 A t-\sqrt{A^2-1}\le
 \sqrt{(A^2+A/2)^2+A^4+(A^2-1/2)^2+1/4}.
\]
But \(t=\sqrt{4.2(A+1/6)^2-2/3}>2.34\),
so the left side exceeds 2.13 and the right is below 2.11.

We are left with four cases, all with \(q_0=0\).
The following bounds use (58),(61),(62). For the two
middle lines bound \(t\) by substituting the two endpoints
into (62). For the last line use \(A=\zeta\),
\(r_3^2=u A,\ C=At/r_3\), and
\((\sqrt P/a)^2=1-1/(1.8(r_1^2+1/2))\).
To calculate \(Z=V\cdot U_3\) in every line use
\[
      Z/C=\frac{t-u\sqrt{D_j}\, t_j}{A\sqrt{4.2}},
       \quad t_1=\sqrt P/a,\quad t_2=a,\quad
       r_3^2=A^2/(1-m^2)-4/7.                              \tag{63}
\]

| \(u,j\) | \(m\) | \(t\) | \(f\) | lower \(C\) | upper \(Z/C\) | upper \(\tau\) |
|---|---|---|---|---|---|---|
| \(0,-\) | \(1/\sqrt2\) | \((2.02,2.04)\) | \((.724,.725)\) | 4.70 | .905 | .80 |
| \(.5,1\) | .5 | \((3.108,3.127)\) | \((.720,.723)\) | 4.87 | .905 | .80 |
| \(.5,2\) | .5 | \((2.97,2.98)\) | \((.8406,.8422)\) | 4.86 | .905 | .75 |
| \(1/\sqrt2,1\) | 0 | \((2.85,2.88)\) |  | 3.68 | .90 | .90 |

For the \(Z/C\) column in the two middle lines one can
replace \(A\sqrt{4.2}\) by \(R-ju\sqrt{4.2}/3\)
in (63). With \(t_j\) replaced by its lower bound
the quotient increases in \(t\) on the indicated intervals.

Here \(\tau\) is the tangent of the first displacement
on the detached \(A_6\) at \(q\). Its bound follows from
(52) at each proposed endpoint. In each line set
\(\sigma\) to the given upper bound on \(Z/C\). Then
\[
 2(C-\sqrt{1-\tau^2})^2-
  (1+3\sigma^2/7)C^2+1-
     2\tau \sigma C\sqrt{30/7}/\sqrt{42}-52\tau^2/42
\]
is positive at the lower \(C\) and increases thereafter,
so that displacement cannot be attained.

Let \(e\) be the new opposite, and \(y=\tau/\sqrt{1-\tau^2}\),
\(\lambda=\sqrt{1+y^2}\). Write \(a_0 y\) for its
height at \(q\), where \(a_0^2\) is one minus its cost
on \(c_1,c_2,D\) and on the retained \(A_5\).
In the first two lines \(n_2\) contacts only \(c_2\),
and \(r_2^2=\beta^2-1<.37^2\). Since \(\beta>1\),
\(e\ne n_2\). With \(\gamma_2=-e\cdot c_2\) we have
\[
             -e\cdot n_2=r_2a_0 y-\beta\gamma_2.
\]
But \(0<r_2a_0 y<.37(4/3)<.5\), impossible for any
\(\gamma_2\).

For the last two lines, \(A>1\) similarly ensures
\(e\ne n_3\). Write \(\gamma_1,\gamma_3\) for the
weights at \(c_1,D\), respectively. Then
\[
 -e\cdot n_3=a_0(r_3 y-\sqrt{3/7}\,\lambda)
                   -A(\gamma_3+m\gamma_1)/(1-m^2).
\]
In the third line \(1.117<r_3<1.127\), and in the
fourth \(.916<r_3<.918\). The upper bounds on \(\tau\)
give \(r_3 y-\sqrt{3/7}\lambda<.40\) in both.
Hence \(\gamma_3=m\gamma_1=0\) and
\(y^2=(3/7)/(r_3^2-3/7)\).

In the third line this leaves
\[
 -e\cdot n_1=r_1a_0y,\qquad r_1r_3=m\alpha A/(1-m^2).
\]
Here \(1.08<\alpha<1.09,\ 1.169<A<1.175\),
so \(.52<r_1y<.56\). In the last line instead
\(-e\cdot n_2=r_2a_0y-\beta\gamma_2\),
with \(r_2=1/(2r_3)\) and \(.55<r_2y<.57\).
A positive \(\gamma_2\) makes this last product negative
since \(a_0\le\sqrt{3/4}\). All remaining products
are in an open label gap since \(a_0\) equals 1 or
is at most \(\sqrt{3/4}\). This completes the exclusion
of the detached pair.


## The first wall cannot attach to 8 in \(A_9\)

In this case the second wall misses the retained chain.
Write
\[
 c_1=H p-\alpha\omega_1-\omega_8/2,\quad
 c_2=s p-b\omega_1-\beta\omega_2,\qquad
 e=2\alpha,\quad D=\sqrt{.8}(e+.5),\quad v=e^2-1.
\]
As in (41), the normalized first wall after clearing
\(3,\ldots,9\) has height \(S=2H=\sqrt{v+D^2}\).
Set \(y=(x_1-x_2)/\sqrt2,\ h=(x_1+x_2)/\sqrt2\).
The first pair gives
\[
 \begin{split}
 w&=\sqrt{v+b^2},\qquad
 s=(beS+Dw)/v,\quad \beta=\sqrt{(s^2+1-b^2)/3.2}-b/2,\\
 C^2&=e^2+D^2+s^2,\qquad J^2=1.25(C^2-1-w^2),\\
 C-1&\le wy+Jh,\qquad C\le(8+\sqrt{25-3w^2})/3 .
 \end{split}                                                   \tag{64}
\]
Use the decreasing convex dependence of \(s\) on \(e\)
from (43), with the same proof. In particular
\((C^2)''\ge3.6\). Both \(C\) and \(w\) increase with \(b\).

### A pure second wall

If \(b=0\), the pure second label tests above require
seven, eight, nine, or \(s>1.57\) in the dotted case.
Here \(s=D/\sqrt v<1.50\) even at \(\alpha=\cos(\pi/5)\).
For eight and nine the forced value of \(\alpha\) lies
in a gap. More explicitly, the following entries are
squared heights. The last two columns evaluate \(D^2/v\)
at the endpoints of the indicated gap in \(\alpha\).

| label at 2 | \(3.2\beta^2-1\) | labels at 1 | left endpoint | right endpoint |
|---|---|---|---|---|
| 8 | \((1.7313,1.7315)\) | \(12,13\) | \((1.7316,1.7319)\) | \(<1.73\) |
| 9 | \((1.8256,1.8258)\) | \(8,9\) | \((1.8263,1.8268)\) | \(<1.82\) |

At seven we have \(2.08<e<2.09\).
Put \(B=\beta^2\). Project \(n_1\) off \(n_2,c_2\),
as in (17), but keep the first coordinate separate.
This requires
\[
 .922<\sqrt{B(3.2B-1)}-\sqrt{(1-B)(4B-3)}
       \le\sqrt2(2B-1)x_1+(x_2+x_3)/\sqrt2 .
\]
Thus \(x_1<.58\), since replacing the last term by
\(\sqrt{.5-x_1^2}\) gives a function decreasing from
a value below .92 on \([.58,1/\sqrt2]\).
On the other hand (64) gives \(C>3.35\),
\((J+w)/\sqrt2<3.40,\ (J-w)/\sqrt2<.81\).
Hence
\(C-1<3.40x_1+.81\sqrt{.5-x_1^2}<2.31\), impossible.

### A contact to 1

If \(b\ge1/\sqrt2\), first take \(b=1/\sqrt2\)
for the lower bounds. At the first label five,
\(s>3.30\), violating \(s^2/(1-b^2)\le160/9\).
At seven \(C>4.032\) but (64) gives \(C<4.0315\),
using \(1.801937<e<1.801939\). From label eight on,
\(w^2>2.91\) makes \(C<4.012\). But at \(e=1.85\)
we have \(C^2>16.21,\ |(C^2)'|<.3\), so \(C^2>16.19\)
everywhere by the second derivative bound.

Take \(b=.5\). At the first label five, \(s>2.73\).
Using the \(H_3\) on \(c_1,n_1,c_2\), the face
comparison on \(n_1+\alpha c_1+c_2/2\) requires
\[
 \sqrt{.552(.75-\alpha^2)}>
 y+F(c_2)/2\ge\tfrac12(s-\sqrt{.625}\sqrt{s^2+.75}) .
\]
But the left side is below .23 and the right exceeds .23.

Thus \(e\ge 2\cos(\pi/7)>1.80\), and \(C\) increases
here since \((C^2)'(1.80)>1\). In particular \(e<2.25\)
by (64) there. If \(e>2\), the endpoints \(2,2.25\)
in (64) give \(1<\beta<1.12\).
The timelike comparison on \(n_2+\beta c_2\) requires
\[
   \beta s-\sqrt{\beta^2-1}\le W,\qquad
   W^2=(\beta^2+\beta/2)^2+(\beta^2-1/2)^2+1/4 .
\]
It fails throughout. Indeed the left minus right exceeds
.03 at 1.12 and decreases up to there. Use
\(s=\sqrt{3.2(\beta+.25)^2-.75}\),
\(s+\beta s'<4.8,\ W'\ge W'(1)>2.86\) by convexity
and \(\beta/\sqrt{\beta^2-1}>2.21\).

For a finite first label at least seven the \(I_2\)
comparison on \(n_1+\alpha c_1\) and the timelike
one on \(n_1+\alpha c_1+c_2/2\) give
\[
 \begin{split}
 y&<\sqrt{.393(1-\alpha^2)},\\
 .75y+s/2-(\beta+.25)\sqrt{.5-y^2}
       &\le y+F(c_2)/2<\sqrt{\alpha^2-.75}.                \tag{65}
 \end{split}
\]
The following bounds result from (64),(65). For the
last column use the second inequality at seven through
nine and the first at ten and above. All cosine intervals
in this section can be obtained by the alternating cosine
series through degree ten with
\(3.1415926<\pi<3.1415927\).

| first label | lower \(s\) | upper \(\beta\) | lower \(C\) | upper \(w\) | upper \(J\) | upper \(y\) |
|---|---|---|---|---|---|---|
| 7 | 2.46 | 1.22 | 3.68 | 1.581 | 3.57 | .10 |
| 8 | 2.417 | 1.19 | 3.697 | 1.633 | 3.54 | .15 |
| 9 | 2.387 | 1.171 | 3.709 | 1.669 | 3.534 | .189 |
| 10 | 2.366 | 1.160 | 3.718 | 1.694 | 3.532 | .194 |
| \(\ge11\) | | | 3.72 | | | .177 |

For seven and eight substitute the bounds on \(y\)
in (64) with \(h\le\sqrt{.5-y^2}\). Here one can use
\(J^2=1.25(D^2+s^2-.25)\) to obtain the tabulated bounds.
For eleven and above use \(w>1.711\).
The difference \(C-1-wy-J\sqrt{.5-y^2}\) increases
in \(C,w\) and decreases in \(y\) on
\(3.72\le C\le13/3,\ 1.711\le w<2.1,\ 0\le y\le.177\),
by differentiation. It is positive at the tested endpoints.

For nine and ten \(\beta>1.169,1.158\), respectively.
Use the same \(n_2+\beta c_2\) comparison as above but
add the inequality of the corner before applying Cauchy.
With \(Y\) the upper bound on \(y\) this gives
\[
 \begin{split}
 \beta s-\sqrt{\beta^2-1}+C-1
   &\le (w+(1+\beta)/2)y+
           (J+2\beta^2+\beta/2-.5)h+x_3/\sqrt2\\
   &\le (w+(1+\beta)/2)Y+
       \sqrt{(.5-Y^2)((J+2\beta^2+\beta/2-.5)^2+.5)} .
 \end{split}
\]
Indeed the latter expression increases up to \(Y\).
At nine the left side exceeds 4.89 and the right is
below 4.884. At ten they are above 4.86 and below 4.86,
respectively. This excludes the attachment.


## An attachment to 9 from the first wall, with pure second wall

Assume
\[
 c_1=H p-\alpha\omega_1-\omega_9/2,\qquad
 c_2=S p-\beta\omega_2 .
\]
With \(e=4\alpha/3,\ D_0=\sqrt{.8}(e+1/6)\), (41) gives
\[
 S^2=\frac{D_0^2}{e^2-1}=\frac{(8\alpha+1)^2}{5(16\alpha^2-9)},
 \quad
 \beta^2=\frac{36\alpha^2+4\alpha-11}{4(16\alpha^2-9)},
 \quad H^2=1.8\alpha^2+.2\alpha-.55.                       \tag{66}
\]

### The case of a finite first label of at least seven

Here \(\beta\) must be dotted. Otherwise \(S<1.36\)
by the pure second label tests, whereas (66) gives
\(S>1.52\) even at \(\alpha=1\). The dotted comparison
\(1-1/\beta^2\ge .7^2/6\) excludes labels at least fifteen
by (66). Thus the label at 1 lies between seven and
fourteen. In particular \(1.57<S<1.85,\ a=S/\sqrt{1+S^2}<.88\).

Use the third wall of (58), which is distinct from both
by deletion 3. Put \(g=-c_2\cdot D\) for the normalized
product, but use \(m\) here for the negative **actual**
product of the first and third walls. The proof at (60)
up to \(g=0\) or \(g=.5,\ q_0=0\) uses just \(S\), the
first identity in (60) and the cosine cap, so it applies
unchanged. We will use
\[
 J=(1+\alpha)(4-3\alpha),\qquad
 M=\frac{14\alpha^2-\alpha-8}{2\sqrt{7J}},\qquad
 w=\frac{16\alpha^2-9}{4J}=\frac1{4\beta^2-3}.
\]
Both \(M,w\) increase with \(\alpha\). The following
bounds follow by substitution into (66) and the last display.

| label | \(M\) | \(w\) | upper \(a\) |
|---|---|---|---|
| 7 | \((.296,.297)\) | \((.404,.405)\) | .88 |
| 8 | \((.371,.373)\) | \((.492,.494)\) | .868 |
| 9 | \((.427,.428)\) | \((.559,.561)\) | .861 |
| 10 | \((.468,.470)\) | \((.611,.613)\) | .856 |
| 11 | \((.5005,.502)\) | \((.651,.653)\) | .8517 |
| 14 | \((.561,.564)\) | \((.729,.732)\) | .848 |

Suppose \(g=.5\). A left contact would require
\[
       (a-K)t\ \ge\ .5\sqrt{1-a^2}+.186+\frac{.254}{t+.1}.
\]
Indeed even omitting the fraction gives \(t>3.6\).
Then \(K(R-t)+d_jL\) is increasing in \(L\), and at
\(1/\sqrt3\) use \(R-t=(2/3)/(R+t)\).
This gives \(t>4.1\) using \(a<.88\).
If \(S\ge1.70\) it contradicts \(S^2+t^2+St\le26.25\).
Otherwise \(a<.862,\ t<4.84\) already contradict
the display.

With no left contact, the same product calculation as
in (51) now gives
\[
   m=\alpha\beta w+M\sqrt{1+3w/4},
   \qquad
   t=\frac{S/2+E\sqrt{v+1/4}}{v},\quad
   E=\sqrt{4.2}\,2\beta/3,\quad v=4\beta^2/3-1 .
\]
For example \(HS=\beta(8\alpha+1)/5\),
\(M=(HE-\sqrt{4.2}(\alpha/3+1/14)S)/\sqrt v\).
At seven the product is between .75 and .78 and at
eight between .942 and .950, both open gaps.
At nine and above \(1<m<1.46,\ H>1.11,\ t>3.65\).
For \(m\) use the increasing dependence of \(\beta w\)
on \(\alpha\). For \(t\), both \(S/v,E/\sqrt v\)
decrease in \(\beta\) so use the value at label nine.
Clear \(n_4,\ldots,n_9\) from \(c_1\), leaving squared
length \(4/7\). Then clear \(D,c_2\) as at (61).
The normalized timelike projection would have
\[
 C=\frac{.75 H+m(t+S/2)}{\sqrt{.75(m^2-3/7)}}>6 ,
\]
using \(m<1.46\) after dividing through by \(m\).
Thus \(g=0\).

Now direct substitution as in (51) gives
\[
 m+\frac{k\delta}7=
 \begin{cases}
 M\sqrt{1-q_0},&u=0,\\
 M\sqrt{1-q_0-u^2+wu^2}+\alpha u(w-1),&j=1,\\
 M\sqrt{1-q_0+4wu^2}+2\alpha u w,&j=2 .
 \end{cases}                                                \tag{67}
\]
For verification the two equations to solve for \(T,B\),
the actual height and spatial coefficient along \(U_3\),
are \(ST=EB+2\beta ju/3\) and
\(B^2-T^2=1-4u^2/3-q_0\).
Subtract from \(HT\) the quantities
\(\sqrt{4.2}(\alpha/3+1/14)B,\ 2(3-j)\alpha u/3\)
and \(k\delta/7\).

When \(u=0\) and there is no right contact,
\(M\) misses the product spectrum by the table.
With a right contact use
\[
       A=\frac{(8\alpha+1)\sqrt{1-q_0}}{2\sqrt{7J}}
                      -(7-k)\delta/7 .
\]
The first fraction without \(\sqrt{1-q_0}\) is below
1.142. A simple at \(k=6\) gives \(m<0\). Every other
right contact gives \(A<.5\), with zero impossible by
the native test for a lone simple or double.

Suppose \(j=1\). A five exceeds the cap on \(a\)
by (62) at \(T=\sqrt{35(1-L^2)}\), using just
the first equation there. For fixed \(u,q_0,\delta\)
the second line of (67) increases with \(\alpha\).
Indeed \((\alpha w)' >1\) on \([.90,.975]\).
It decreases in \(u\).
Without a right contact, at \(u=.5\) even the seven
gives \(m>.003\) and the fourteen gives \(m<.44\).
At \(u=1/\sqrt2\), seven and eight give \(m<0\),
and from nine on \(0<m<.44\). With a right contact
both weights are simple and \(k=1,6\). At \(k=6\)
we have \(m<0\), and at \(k=1\) it is negative
through eight and in \((0,.3)\) from nine on.

Suppose \(j=2\). Substitution at the same height cap
gives \(a>.8517\), and \(a>.90\) if there is a right
contact or \(u\ge1/\sqrt2\). Thus \(u=.5,\ q_0=0\)
and only labels seven through ten occur. The product
\(M\sqrt{1+w}+\alpha w\) is in \((.713,.719)\) at
seven and \((.904,.914)\) at eight. At nine and ten
\(1<m<1.20\), and \(t>4.3\) by the first identity
of (62) with \(a<.861\). Project \(c_1\) off
\(n_4,\ldots,n_9,D\) to get
\[
         C=(H+mt)/\sqrt{m^2-4/7}>6 ,
\]
again impossible. This excludes the indicated
first labels.


### A five at 1

At \(\alpha=\cos(\pi/5)\) the third wall is still
distinct by deletion 3. Formula (66) gives
\[
  2.75<S<2.76,\quad 1.63<\beta<1.65,\quad
  .128<w<.131,\quad .039<M<.041 .
\]
The proof excluding \(g>1\) at (60) applies with
\(.812,.188,2.76\) in place of \(.813,.187,2.72\):
the tangent line at 1.55 still has positive slope
and intercept greater than 6. For \(0<g<1\) the same
proof that the spatial correlation is at least \(K\)
uses only \(t>1.9\), immediate since
\((.941-K)t>.5/\sqrt{1+2.76^2}+.18\) for \(L>0\).
Thus either \(g=0\) or \(g=.5,\ q_0=0\).

In fact both cases can use (67). Put
\(Y=2\beta ju/3+g\). In its verification replace
\(2\beta ju/3\) by \(Y\) to obtain
\[
 \begin{split}
 m+k\delta/7={}&2\alpha\beta wg+
     M\sqrt{1-q_0-4u^2/3+3wY^2}\\
    &+\begin{cases}
       \alpha u(w-1)&j=1,\\
       2\alpha u w&j=2.
      \end{cases}
 \end{split}
\]
The first two terms are positive in sum and together
less than .25, since \(u<.81,\ Y<2.29\).
If \(u=0\), their sum lies below .5 and any right
contact forces \(g=0\) and then \(m<0\).
For \(j=1,\ u>0\) the last term is below \(-.35\).
For \(j=2,\ u>0\) it lies between .10 and .18.
Thus with no right contact \(m\) is in a gap or
negative. With a right contact both weights are simple,
\(g=0\), and we subtract \(1/14\) or \(3/7\) from
a quantity between .10 and .18. This is impossible.


### The dotted first label

At \(\alpha>1\), (66) gives \(S<1.53\). Thus \(\beta\)
is finite of label seven, eight or nine. We need no third
wall for this case.

Take the vertex \(q=Cp-V\) on \(n_2,c_2,n_4,\ldots,n_9,c_1\).
The last seven are an \(A_7\) in the indicated order.
Put \(J=1/(4(1-\beta^2)),\ r_i=-q\cdot n_i\) and
let \(D_1=H_1p-W_1\) be the unit projection of \(c_1\)
off \(n_4,\ldots,n_9\). The two old normals \(n_1,n_3\)
each touch \(n_2\) with weight \(1/2\), and contact
opposite ends of the \(A_7\) with respective weights
\(\alpha,1/2\). The inverse gives
\[
 \begin{split}
  C^2&=1+4JS^2+H_1^2,\qquad
  r_3^2=J-9/16,\qquad r_1r_3=J+\alpha/8,\\
  V^\sharp&=\sqrt2(r_1+r_3,r_3,r_3),\qquad
  H_1=H\sqrt{7/4},\\
  W_1^\sharp&=\sqrt{7/2}(\alpha+1/14,1/14,1/14).
 \end{split}                                                  \tag{68}
\]
Here and below pad uncentered vectors with zeros.
The first unit dual in this \(A_7\) is
\((\sqrt{48}\,U+D_1)/7\), where \(U\) is the first
unit dual of \(n_4,\ldots,n_9\) and
\(U^\sharp=(1,1,1,7)/\sqrt{42}\). Indeed \(D_1\)
is the last unit dual and the product is \(1/7\).

Write \(\tau\) for the first displacement on the new
chain. The following bounds follow from (66),(68).
Use \(1.201<\alpha<1.202\) in the first line,
\(1.14<\alpha<1.144\) and \(1.108<\alpha<1.112\)
in the next two. Equivalently one can solve
\((S^2-.8)e^2-(4/15)e-S^2-1/45=0\) for \(e=4\alpha/3\).

| second label | lower \(C\) | upper \(H_1\) | \(r_3\) | upper \(V^\sharp_1,V^\sharp_2\) | upper \(\tau\) |
|---|---|---|---|---|---|
| 7 | 3.67 | 2.004 | \((.8748,.8751)\) | \(3.629,1.238\) | .90 |
| 8 | 4.04 | 1.89 | \((1.069,1.071)\) | \(3.97,1.516\) | .84 |
| 9 | 4.45 | 1.83 | \((1.254,1.256)\) | \(4.35,1.777\) | .75 |

For the last column each displayed endpoint fails
\[
  2(C-\tau H_1/7-\sqrt{1-\tau^2})^2\le
  |V^\sharp+\tau(\sqrt{48}\,U^\sharp-W_1^\sharp)/7|^2.
\]
Let the opposite there have height \(\sqrt{1-Q}\,y\),
with \(Q\) its retained cost on the new \(A_6\),
\(y=\tau/\sqrt{1-\tau^2},\ \lambda=\sqrt{1+y^2}\).
It must be perpendicular to the \(I_2\) and therefore
differs from \(n_3\). Its negative product with \(n_3\)
is \(\sqrt{1-Q}(r_3 y-\lambda\sqrt{7/16})\).
This is below .5 in every line, and hence zero.
It follows that
\[
 y^2=\frac7{16(J-1)},\qquad
 \Gamma=\lambda\sqrt{4/7}=\sqrt{4/7+1/(4(J-1))}.
\]
The weight at \(n_4\) is
\[
       \Gamma\sqrt{1-Q}-(7-k)\delta/7,\qquad
       Q=2k(7-k)\delta^2/7
\]
for one retained weight \(\delta\) at position \(k\)
in the \(A_6\), with zero for no contact.
The three \(\Gamma\)'s lie respectively in
\((1.154,1.156),(.961,.963),(.889,.891)\).
For a simple with \(k=2,3,4,5\) or a double at \(1,6\)
the result is negative or strictly between zero and .5.
For a simple at 1 it lies in \((0,.5)\). At 6 a simple
gives \((.800,.807)\) at seven and \((.5,1/\sqrt2)\)
otherwise. At \(Q=0\), the eight and nine also give
gaps. Thus we have label seven and a pure new wall.

### The second motion and the other end of the dihedral

At the new vertex the detached chain is
\(A_6=(n_5,\ldots,n_9,c_1)\). Project \(n_4\) off
the new wall to obtain a timelike direction, since
\(\Gamma>1\). As its height is \(y\sqrt{4/7}\)
and its first axial coefficient \(\sqrt{3/7}\),
we can use the tangent \(\rho=.745<\sqrt3/(2y)\).
Write \(D_2=H_2p-W_2\) for the unit projection
of \(c_1\) off \(n_5,\ldots,n_9\), and \(U'\) for
the first unit dual of those five. Now
\[
 H_2=H\sqrt{12/7},\quad
 W_2^\sharp=\sqrt{24/7}(\alpha+1/12,1/12,1/12,1/12),
 \qquad (U')^\sharp=(1,1,1,1,6)/\sqrt{30}.
\]
With the same uncentering we get \(x\cdot B\ge L\),
where
\[
 \begin{split}
 B={}&\lambda V^\sharp+
    \frac y7(\sqrt{48}\,U^\sharp-W_1^\sharp)
       +\frac{\rho}6(\sqrt{35}\,(U')^\sharp-W_2^\sharp),\\
 L={}&\lambda C-yH_1/7-\rho H_2/6-\sqrt{1-\rho^2}.
 \end{split}
\]
The same original \(x\) must also obey \(x\cdot B_0\ge L_0\)
from the normalized timelike projection of \(n_1\)
off \(n_2,c_2\). Explicitly this projection before
normalizing is \(n_1+2J(n_2+\beta c_2)\), so
\[
 B_0=\sqrt{\frac{2}{J-1}}(2J-1,J,J),\qquad
 L_0=\frac{2J\beta S}{\sqrt{J-1}}-1 .
\]
Using \(.900968<\beta<.900970\) in these expressions
gives \(1.154<y<1.156,\ 1.527<\lambda<1.529\) and
\[
 L>4.35,\qquad L_0>4.27,\qquad
 0<B<(5.177,2.17,2.17,1.36,.81),\qquad
 0<B_0<(4.10,3.29,3.29)
\]
on their respective supports. But
\(2(L+L_0/2)^2>84.1\) and
\(|B+B_0/2|^2<84\), contradicting the light budget.
This excludes the first attachment to 9 with pure
second wall.


## The remaining end attachment in \(A_9\)

Write \(\ell=1,2\) according as the first or second
opposite has the simple contact to 9. We prove that
neither opposite can contact the other's node.

Use (41) for the normalized first pair. Its parameters are
\[
\begin{array}{c|c|c|c}
 \ell&e&D&b\\ \hline
 1&4\alpha/3&\sqrt{.8}(e+1/6)&-c_2\cdot n_1\\
 2&\alpha&\sqrt{.8}(e+\epsilon)&-4c_2\cdot n_1/3
\end{array}
\]
where \(\epsilon/2=-c_1\cdot n_2\) in the second line
and \(\epsilon=0,1\). We again have
\[
 v=e^2-1,\quad w=\sqrt{v+b^2},\quad
 S=\sqrt{v+D^2},\quad s=(beS+Dw)/v,\quad C^2=e^2+D^2+s^2.
\]
In particular \(1<e<2.8\) by (54) with \(w^2\ge e^2-1\).
Write \((S_\ell,e_\ell)=(S,e)\) or \((s,b)\) respectively.

### A scalar bound with a cross contact

Suppose \(b>0\) or \(\epsilon=1\).
Set \(P_*=C-.233 S_\ell,\ W_*=w-.233 e_\ell\).
We claim
\[
                     P_*+.195 W_*^2>2.97,\qquad W_*\ge0 .    \tag{69}
\]
Here and below \(\epsilon=0\) when \(\ell=1\).
For \(\ell=1\) we may take \(b=.5\) as a lower bound
for both terms, since \(b=0\) was excluded above.
In this case \(e>1.20\) since the five gives \(s>7\)
even at \(b=.5\). For \(\ell=2,\ b>0\) take \(b=2/3\)
and \(\epsilon=0\) for lower bounds. Indeed \(s,D\)
are nondecreasing in these substitutions from the
specified lower endpoints, and \(s/C>.233\) by
\(s>\sqrt{.8}+(2/3)\sqrt{1.8}\) and (54).
Also \(b/w>.233\) for \(e<2.8\) and \(b\ge2/3\).
The third case is \(\ell=2,\ b=0,\ \epsilon=1\).
In all three cases \(W_*\ge0\) follows at once.

For clarity the following are lower bounds for \(P_*\)
in the three respective cases, by Cauchy on \(C\).
Add \(.195 W_*^2\) to each to define \(f_i(e)\).
\[
 \begin{array}{c|l|l}
 i&\text{lower bound for }P_* & W_*\\ \hline
 1&.495e+.489D+.717s-.233S&\sqrt{e^2-.75}-.233e\\
 2&.79e+.574s&\sqrt{e^2-5/9}-.233(2/3)\\
 3&.39e+.608D+.457s&\sqrt{e^2-1}
 \end{array}
\]
For the second row use \(C^2=1.8e^2+s^2\).
For the last two rows respectively
\(s=4e\sqrt{1.8e^2-1}/(3v)\) and
\(s=\sqrt{.8(e+1)/(e-1)}\).
All three \(s\)'s are convex by (43), and \(S\)
is concave in row one. Also
\((e\sqrt{e^2-.75})''\le2\).
Thus \(f_1''>.22,\ f_2'',f_3''\ge.39\).
Direct substitution and differentiation give
\[
\begin{array}{c|c|c|c}
 i & e_0 & f_i(e_0)> & |f_i'(e_0)|<\\ \hline
 1&1.64&2.99&.07\\
 2&1.50&3.03&.10\\
 3&1.33&3.01&.08
\end{array}
\]
The tangent parabolas give (69).

### First two bonds at the new corner

The chain at the corner is
\(A_8=(n_3,\ldots,n_9,c_\ell)\) with one detached
singleton. If one of its first two bonds has distinct
opposites, use (1) there. Also allow the second axis
with \(\eta=.23\) as in the previous three-deletion
test. For a unit direction in the first \(j\) duals
of this chain the same derivation as (47) now gives
\[
 \begin{split}
 \mu&\le\lambda\sqrt{\frac{9j}{64(9-j)}},\qquad
 \rho=\sqrt{8/9}\,\mu,\quad
 P=C-\rho S_\ell,\quad W=w-\rho e_\ell,\\
 (P-\eta)^2&\le W^2/2+
  \left(\sqrt{.625}\sqrt{P^2-1+\rho^2-W^2}+\mu\right)^2
                  +(\lambda^2+(64/9)\mu^2)/2 .
 \end{split}
\]
Indeed, if \(a\) is the mean on the retained eight coordinates
in the notation of (47), the perpendicular correction has
coefficient \(\sqrt{8/9}\,a\), so \(|u|^2=1+(64/9)a^2\)
and \(\mu=\lambda a\). In particular \(\rho<.233\),
so \(W\ge W_*\) and \(P+.195W^2>2.97\).

In the right side first substitute the upper bound for
\(\mu\) in each row below. Put \(c=\sqrt{.625}\,\mu/2.5\).
Bounding the remaining square root by
\(\sqrt h\le(h+6.25)/5\) gives
\[
 0\ge(.375-c)P^2-2\eta P+
  1/8+1.5\eta^2-(46/9)\mu^2-c(5.25+8\mu^2/9)
                   +(1/8+c)W^2 .
\]

| direction | upper \(\mu\) | lower bound on the expression |
|---|---|---|
| first bond | .179 | \(.318P^2-.904P-.035+.181W^2\) |
| second bond | .2462 | \(.297P^2-.746P-.392+.202W^2\) |
| second axis | .196 | \(.313P^2-.46P-.322+.186W^2\) |

The first row's tangent at \(P=2.8\), the second's
at \(P=2.97\) and the third's at \(P=2.2\) all give
positive lower bounds by (69). Thus the first three
directions tie and the case of a double with a simple
at the third position fails the second-axis test.

### The two small common opposites

If the common opposite is a pure five at \(n_3\),
its height is below .405. Put \(r_2=-q\cdot n_2\)
at the new corner and \(\beta=-c_2\cdot n_2\).
For \(\ell=2\) the original second axis gives
\(\beta+1/16\le(13/3)(.75)/\sqrt{3.2}\), so
\(\beta<1.76\). But the product with \(n_2\) requires
\[
 .405\sqrt{(16/9)\beta^2+(2/9)\beta-5/9+.25}
 \ \ge\ .405 r_2
 \ \ge\ \cos(\pi/5)(8/9+2\beta/9) .
\]
It fails by squaring and checking the endpoints
\(0,1.76\) of the resulting convex quadratic.
For \(\ell=1\) instead \(r_2^2=\beta^2-5/9\) and
\(.405 r_2\ge(8/9)\cos(\pi/5)\), giving \(\beta>1.90\).
Now \(S^2+3.2(\beta+b/2)^2+b^2=C^2\le169/9\)
forces \(e<1.6\). But the negative product with \(n_1\)
is
\[
   w\sqrt{(16/9)\cos^2(\pi/5)-1}-(2/9)\alpha\cos(\pi/5).
\]
This lies in \((0,.5)\), since \(1.2<e<1.6,\ \alpha=.75e\)
and \(.69<w/e<1\).

The other possible tie is simple at \(n_3\) with
a five at the singleton, of height below .316.
For \(\ell=2\) this requires
\(.316w\ge e\cos(\pi/5)\), impossible since \(w<e\).
For \(\ell=1\) it would require
\(.316r_2\ge\beta\cos(\pi/5)\) unless it is \(n_2\)
itself. Equality of the walls would give
\(\beta=\cos(\pi/5)\). But at \(e=2.8,\ b=.5\)
the lower bound for \(s\) from (41) exceeds 1.78,
while \(\sqrt{3.2(\cos(\pi/5)+b/2)^2+b^2-1}<1.70\).
The former increases in \(b\) with derivative at least
\(eS/v>\sqrt{1.8}\) there, and the latter with derivative
less than \(\sqrt{1.8}\). This proves the claim.

Thus, apart from the earlier double with simple contact
to 3, the only remaining configuration of the first
distinct pair has
\[
       c_1=Hp-\alpha\omega_1,\qquad
       c_2=Sp-\beta\omega_2-\omega_9/2 .
\]


## Excluding the second attachment to 9 in \(A_9\)

For the last pair in the previous display,
\[
 S^2=3.2\beta^2+.4\beta-.55,\quad
 \alpha^2=\frac{S^2}{S^2-.45},\quad H^2=1.8\alpha^2-1 .
\]
The simple cycle, double star and affine path tests
require \(\beta=\cos(\pi/5)\) or \(\beta\ge\cos(\pi/7)\).
We also have \(\beta<1.49\): with \(s=S/.75\),
\(s\ge3.56\) would give
\(P_*=\sqrt{1.8\alpha^2+s^2}-.233s>2.97\).
The consequence of (69) and the exclusion of both
small ties used no cross contact when \(\ell=2\).
Also \(W_*=\sqrt{\alpha^2-1}>0\).

Neither wall closes 3. The second endpoint cosine in
the \(2,3\) polygon is \(1/8\), from the two simple
contacts to opposite ends of the retained \(A_6\).
Thus by the test at (54) this polygon is a quadrilateral.
Use (48) with the rank-nine parameters
\[
 \begin{split}
 q&=2k(7-k)\delta^2/7,\quad h^2=1-(2-j)u^2-q,\quad
 d=1-4u^2/3-q>0,\quad \eta=ju/\sqrt3,\\
 L&=\sqrt{4/7},\quad P=S/L,\quad
 e=\beta/(L\sqrt{.75}),\quad v=e^2-1,\quad
 D=\sqrt{4.2}(2\beta/3+1/14)/L .
 \end{split}
\]
The product magnitude \(G\) of the projected second
and third walls is below .657 by (16) as in (60).
The actual product is therefore zero since otherwise
\(G\ge.5/L\). Thus
\[
 \begin{split}
 G&=k\delta/(7Lh),\quad Y=e\eta+Gh,\quad R=\sqrt{Y^2+vd},
 \quad T=(PY+DR)/v,\quad B=(DY+PR)/v,\\
 A&=B/\sqrt{4.2}-ju/3-(7-k)\delta/7,\qquad T\le\sqrt{35d},\\
 \frac m\alpha&=\frac{eY}{\sqrt3\,v}
      +M\frac R{\sqrt v}-\frac{2(3-j)u}3,\qquad
 M=\frac{\sqrt{4.2}(\beta+4)}{21 LS\sqrt v}.                \tag{70}
 \end{split}
\]
Here \(m\) is the negative product with \(c_1\).
The last line follows from \(HS=\alpha(1.6\beta+.1)\)
by the same elimination as (49). In particular
\(T,B,m/\alpha\) decrease in \(\beta\).

### Contact tests

* With a right contact alone, the conditions on \(G,q\)
  leave a simple at \(k=1,2\) or a double at 1.
  At \(\beta=\cos(\pi/5)\) the respective upper bounds
  for \(A\) are .66, .67 and .13. The first two leave
  only simple bonds, the third an affine star.
* With both contacts we must have \(u=\delta=.5,\ k=1\).
  Now \(d=5/21\). At \(j=1\) the five gives \(T>3.3\)
  and \(\beta\ge.9\) gives \(A<.67\), again leaving
  only simple bonds. At \(j=2,\ \beta=1.13\), we get
  \(T>2.90,\ m<.48\). Thus smaller \(\beta\)'s fail the
  height cap and larger ones fail the gap, since the
  product is strictly positive for \(j=2\).

For the remaining cases let \(w=1/(3v)\).
Without any contacts \(m=\alpha M\) is between .71 and
.73 at the five and in \((0,.49)\) from \(\beta=.9\)
on. With just a left contact we have
\[
 m/\alpha=
 \begin{cases}
 M\sqrt{1-u^2+wu^2}+u(w-1)&j=1,\\
 M\sqrt{1+4wu^2}+2uw&j=2 .
 \end{cases}
\]
At \(j=1\) the expression decreases with \(u\).
For the five all three weights give \(0<m<.49\).
From \(\beta=.9\) the double or heavier gives \(m<0\).
For a simple the labels seven through nine give
\(0<m<.11\), while \(m<0\) at \(\beta=.951\) and
above. For the narrow test at nine use
\(.939692<\beta<.939694\), giving \(.002<m<.006\).

At \(j=2\) a double or higher gives \(T>3.5\)
even at \(\beta=1.2,\ u=1/\sqrt2\). This violates
the height cap since \(T/\sqrt d\) increases with \(u\)
by (70). From \(\beta=1.2\) on, \(0<m<.5\) for both
weights by substitution at \(u=\cos(\pi/5)\).

### The remaining corner

Take \(j=2,\ u=.5\). At the five \(T>5\), too large.
From \(\beta=.9\) on, \(0<m<.99\).
Project \(p\) off the first three walls after clearing
the right chain. The resulting vertex \(q'=Cp-V\)
has \(A_2=(c_1,c_3)\) when \(m=.5\), and in every
case a detached \(A_7=(n_4,\ldots,n_9,c_2)\). We have
\[
            C^2=1+H^2+P^2+(T+mH)^2/(1-m^2).
\]
If \(m\ge1/\sqrt2\) then \(\beta<1\) and \(T>3.45\)
by (70) at 1. Now \(H>1,\ P>2\) give \(C>6\).

Thus \(m=.5\). The values at 1.085 and 1.095
bracket .5 in (70), giving
\[
  1.085<\beta<1.095,\quad 3.12<T<3.18,\quad
  2.52<P<2.56,\quad H>1.02,\quad C>5.09 .
\]
Using the equations on the second and third walls
as in (49) gives
\[
 \frac{Z}{C}=\frac{V\cdot U_3}{C}
  =\frac{T-S/(2\beta)}
          {\sqrt{T^2+2/3}-\sqrt{4.2}(1/3+1/(28\beta))}<.91 .
\]
For example \(S/(2\beta)>.88\) by monotonicity on
this interval and the denominator exceeds
\(\sqrt{T^2+2/3}-.752\).
From the projections of the old \(n_1,n_3\) at \(q'\)
with \(r_i=-q'\cdot n_i\) we get
\[
  r_1^2=4\alpha^2/3-1,\quad r_3^2=4A^2/3-9/16,\quad
  r_1r_3=2\alpha A/3.
\]
In particular \(r_1<.73,\ r_3^2=S^2/2.4,\ 1.23<r_3<1.25\)
and \(A>1.2\).

The tangent \(\tau\) of the first \(A_7\) displacement
at \(q'\) must be below .70. To see this, take \(\tau=.70\)
in the same decomposition of the first dual as at (68),
with unit projection of \(c_2\) in place of \(D_1\).
Write \(P'=C-\tau P/7>4.83\),
\(Z'=Z-\tau D/7\), and \(\mu=\tau\sqrt{48}/(7\sqrt{42})<.107\).
Then \(0<Z'<.92P'\) by the preceding bounds.
As in (52), uncentering requires
\[
 2(P'-\sqrt{1-\tau^2})^2\le
  (P')^2-1+3(Z')^2/7+2\mu Z'\sqrt{30/7}
                         +\tau^2+10\mu^2.
\]
Here the squared spatial length is \((P')^2-1+\tau^2\)
before uncentering, and the two mean corrections are
those of the first three coordinates and the first
unit dual of the old \(A_6\). The inequality fails
already at \(P'=4.83\) after replacing \(Z'\) by
\(.92P'\), and the gap increases thereafter.

Let \(d'\) close that direction with height \(a_0 y\),
\(y=\tau/\sqrt{1-\tau^2}\), where \(a_0^2\) is one
minus its retained cost. If the weights on \(c_1,c_3\)
are \(\gamma_1,\gamma_3\), we get
\[
 -d'\cdot n_3=a_0(r_3 y-\sqrt{7/16}\sqrt{1+y^2})
                  -\tfrac43 A(\gamma_3+\gamma_1/2).
\]
The walls are distinct since \(A>1\), and the first
term is below .31. Thus both weights and the product
vanish. This forces \(y^2=(7/16)/(r_3^2-7/16)\).
But then \(0<-d'\cdot n_1=r_1a_0y<.47\).
This excludes the last end attachment.

In particular the proposed reductions for connected
\(A_9\) now leave only the double at 2 with simple
attachment to 3, treated in part at (57).


## Completing the double with a simple attachment to 3 in \(A_9\)

Keep the original vector \(x\) and the notation at (57).
There \(P=0,\ 1.39<y<2.32,\ g=ry-L\lambda>1\).
The next vertex
\[
       q'=\lambda q-yU,\qquad \lambda=\sqrt{1+y^2}
\]
has \(B_3=(n_1,n_2,c_2)\) and a perpendicular rank-six
diagram \(Z\) on \(d,n_5,\ldots,n_9\). The latter can
be disconnected. No initial restriction on its type
is needed.

### Retain the first dotted contact in every movement

Besides the usual farthest comparison we have a fixed
linear row on the same \(x\). Project \(n_1\) off
\(c_1\) to get \(n_1+\alpha c_1\), timelike and feasible
after normalization. Thus
\[
 x\cdot W\ge l,\qquad
 W=\frac1{\sqrt2}(2\alpha^2-1,1,0,0),\qquad
 l=\alpha H-\sqrt{\alpha^2-1}.                             \tag{71}
\]
In particular \(l>.721,\ |W|^2<1.324\), and
\(E=W_1+W_2=\sqrt2\alpha^2<1.615\).
For the numerical margins one may use
\[
\begin{gathered}
 3.2999<T<3.3000,\quad 3.4481<C<3.4482,\quad
 2.2771<k<2.2773,\quad
 2.3794<c=C\sqrt{10/21}<2.3796,\quad
 1.6101<r<1.6103 .
\end{gathered}
\]
Here \(\alpha^2=S^2/(S^2-.45)\), \(H^2=1.8\alpha^2-1\).

Set \(U_* = T p-C U_3\), the unit dual of \(c_2\)
in \(B_3\). Let \(Y=\sigma U_*+w\) be a unit
vector there, with \(w\) on the \(A_2\) of \(n_1,n_2\).
Then \(w\) has zero sum on the first three coordinates
and norm \(\sqrt{1-\sigma^2}\).
For any feasible displacement \(\rho\) from \(q'\)
along \(-Y\), write
\[
 v=k\lambda+y/\sqrt{42}-\rho c\sigma,\quad
 b=7y/\sqrt{42},\quad
 h=C\lambda-\rho T\sigma-\sqrt{1-\rho^2}.
\]
Uncentering \(q'-\rho Y\) requires
\(h\le x\cdot((v,v,v,b)+\rho w)\).
Add \(\nu\ge0\) copies of (71) before applying Cauchy.
We obtain
\[
 2(h+\nu l)^2\le 3v^2+b^2+\rho^2(1-\sigma^2)
       +2\nu(Ev+\rho W\cdot w)+\nu^2 |W|^2.               \tag{72}
\]
All uses below have \(h>0\). The comparison becomes
strictly harder as \(y\) increases: the derivative
of \(h\) is \(C y/\lambda\), exceeding
\[
 \sqrt{\tfrac12(3(ky/\lambda+1/\sqrt{42})^2+49/42)}
\]
for \(y/\lambda>.81\), and this last quantity bounds
the derivative of the norm on the right after division
by \(\sqrt2\).

First take \(\rho=0,\ \nu=3.1\). At \(y=1.935\)
we have \(h>6.509,\ v<5.260,\ b<2.091\).
Substitution violates (72). This proves
\(y<1.935\).

Next, the opposites for \(n_2,c_2\) must **tie**.
Otherwise (3) gives a feasible displacement on their
dual cone of at least
\(\rho=\sqrt{2K/(1+K)}\) with \(K=\sqrt{2/3}\).
Use this smaller displacement by convexity of the segment.
In the cone,
\[
    K\le\sigma\le1,\qquad
    w=\sqrt{1-\sigma^2}(1,1,-2,0)/\sqrt6 .
\]
Take \(\nu=1.2\) and \(y=1.39\).
Using \(\rho^2=2\sqrt6-4\) in (72) requires
\[
\begin{split}
0\ \ge\ f(\sigma)={}&2(6.451-3.129\sigma)^2
 -3(4.1145-2.255\sigma)^2-1.502^2-.9(1-\sigma^2)\\
 &-3.876(4.1145-2.255\sigma+.388\sqrt{1-\sigma^2})-1.907 .
\end{split}
\]
Indeed \(h+1.2l>6.451-3.129\sigma\) and
\(v<4.1145-2.255\sigma\).
But \(f\) is convex, \(f(.97)>.11\) and
\(|f'(.97)|<.5\). Its tangent is positive on the
whole interval. This proves the tie.

### The other bond

For a unit vector in the cone of the duals of \(n_1,n_2\)
in \(B_3\), now \(0\le\sigma\le\sqrt{2/3}\).
Use (72) with \(\nu=0\). At each of the displacements
below the weakest test is at \(\sigma=\sqrt{2/3}\).
Indeed writing \(N^2=(3v^2+b^2+\rho^2(1-\sigma^2))/2\),
the derivative of \(h-N\) in \(\sigma\) is
\[
           \rho\left(-T+\frac{3cv+\rho\sigma}{2N}\right)<0
\]
by \(N>2.7\) and \(\sqrt{3/2}\,c<2.92\).
The last two columns give bounds at that endpoint.
As above the indicated displacement is impossible
for all \(y\) from the stated threshold up.

| lower \(y\) | displacement \(\rho\) | lower \(h\) | upper \(N\) |
|---|---|---|---|
| 1.39 | .94 | 3.029 | 3.023 |
| 1.51 | .925 | 3.370 | 3.366 |
| 1.60 | \(\sqrt{2/(1+\sqrt2)}\) | 3.637 | 3.635 |

For the last line use \(K=1/\sqrt2\) in (3). Thus
for \(y\ge1.60\) all three directions tie. We show
this must also happen for smaller \(y\).

Let \(f\) be the common opposite for \(n_2,c_2\) at
\(q'\), with weights \(a_1,a_2,a_3\) at \(n_1,n_2,c_2\).
Let \(W_0\) be its cost on \(Z\), and \(s=-q'\cdot f\).
Use \(\chi=-f\cdot D\), where \(D=yq-\lambda U\)
as at (57). This is nonnegative since \(D\) is the
normalized projection of \(d\) off \(n_5,\ldots,n_9\).
In particular \(\chi^2\le W_0\). By the \(B_3\) inverse,
\[
 \begin{split}
 s^2&=2a_1^2+4a_2^2+3a_3^2+
        4a_1a_2+2\sqrt2 a_1a_3+4\sqrt2 a_2a_3+W_0-1,\\
 a_1^2+a_3^2+W_0&<1,\qquad
   \tfrac43(a_1^2+a_1a_2+a_2^2)+W_0<1,\\
 t_2'&=\frac{s}{a_1+2a_2+\sqrt2 a_3}.
 \end{split}                                                \tag{73}
\]
The two strict inequalities are for deletion of
\(n_2,c_2\), respectively. The old \(n_3,c_1\)
are distinct from \(f\) since neither can survive both
deletions (for \(n_3\), use \(g>1\) after clearing
\(n_5,\ldots,n_9\)). Their products give
\[
 \begin{split}
 h_3=-f\cdot n_3&=r's-g\chi-B,\quad r'=r\lambda-Ly,\\
 h_1=-f\cdot c_1&=R(\lambda s-y\chi)-\alpha A,\\
 B&=(1+1/\sqrt2)a_1+(2+\sqrt2)a_2+
                                  (3/2+\sqrt2)a_3,\\
 A&=2a_1+2a_2+\sqrt2 a_3.
 \end{split}                                                \tag{74}
\]
Indeed the component of \(n_3\) in \(Z\) is \(-gD\)
and that of \(c_1\) is \(-RyD\).

Suppose \(y<1.60\), so \(r'<1.992\).
By (73) at most one of \(a_1,a_2\) is positive,
and a single weight is impossible: with only
\(a_1,a_2,a_3\), respectively, the bounds on \(s^2\)
are \(2a_1^2/3,8a_2^2/3,2a_3^2\). Each gives
\(B/s>2.06\), contradicting (74).

If \(a_1,a_3>0\) and \(a_3=.5\), the first inequality
in (73) gives \(W_0<.5\), so deletion of \(n_1\)
also costs \(2a_3^2+W_0<1\). Thus all three tie.
For a larger \(a_3\), deletion of \(n_2\) forces
\(a_1=.5,\ a_3=1/\sqrt2\) or \(\cos(\pi/5)\) and \(W_0=0\).
The former gives \(B/s>2.06\).
For the latter, project \(f\) off \(c_2,Z\).
In the \(n_1,n_2\) polygon its direction makes
an angle \(\delta\) toward the first axis from the
second with
\[
  \sin\delta=\frac{a_1}{\sqrt{a_1^2+(A-a_1)^2}}>.22.
\]
This follows since the coefficient on the second unit
dual is \(A-a_1\) and the perpendicular part has length
\(a_1\). If the first opposite differs, the direction
of its projected normal lies between the first axis
and this one by the two shadow inequalities of (3).
Thus the spatial correlation is at least
\(\cos(\pi/4-\delta)>.84\). Construction (3)
would give a displacement above .94, impossible.

If \(a_2,a_3>0\), use \(r't'_2\ge B/A\).
For \(1.39<y<1.51\), \(r'<1.9285\) and \(t'_2<.94\)
give \(r't'_2<1.813\), whereas \(B/A>1.814\)
already at \(a_2=\cos(\pi/5),a_3=.5\), its minimum.
For \(1.51\le y<1.60\), \(r't'_2<1.992(.925)<1.843\).
If \(a_2=.5\), \(B/A>1.85\) even at \(a_3=.5\).
At \(a_2\ge1/\sqrt2\) the identity
\[
       (t'_2)^2=1-(1-a_3^2-W_0)/A^2
\]
violates \(t'_2<.925\) for \(a_3\ge1/\sqrt2\)
or \(a_2=\cos(\pi/5)\). With the remaining
\(a_2=1/\sqrt2,\ a_3=.5\), the same inequality
requires \(W_0=0\). But then \(B/s>1.998\).

### Three tied directions

We may now add the deletion inequality
\[
        2a_2^2+2\sqrt2 a_2a_3+2a_3^2+W_0<1 .
\]
Thus a positive \(a_2\) or \(a_3\) must be simple,
and they cannot both occur. For either alone
\(B/s\ge1+\sqrt2\), whereas \(r'<2.242\)
since \(y<1.935\). For \(a_1\) alone
\(s<\sqrt{2/3}a_1\), whence \(R\lambda s<2\alpha a_1\),
contradicting \(h_1\ge0\).

It remains that \(a_3=.5\), with
\(a_1=.5,1/\sqrt2,\cos(\pi/5)\).
The last two require \(W_0=0\). At \(a_1=.5\)
we have \(W_0<.5\). On \(Z\), a contact of cost below
.5 is possible only at the end of an \(A\) component
with a simple bond. This follows from the inverse
diagonals for \(A,B,D,E\), the only types occurring
by adding \(d\) to \(A_5\). Thus \(W_0\) is
\(0,1/4,5/12,3/7\). At \(W_0=0,\ a_1=.5\) we have
\(r's<B\). At \(W_0=1/4\), \(d\) is the contacted
singleton, so \(\chi=.5\) and again \(h_3<0\).
At \(W_0=3/7\), the contact cannot be to the endpoint
\(d\), since then \(\chi\ge.5\) and \(h_3<0\).
At the other endpoint of the \(A_6\), the inverse
on the retained \(A_5\) gives
\(\chi=(1/4)(2/6)/\sqrt{7/12}=1/\sqrt{84}\).
At \(W_0=5/12\) the contact is to the \(A_5\)
and \(\chi=0\). In both cases
\(W_0-\chi^2=5/12\).

For the three remaining cases (74) gives
\(0\le h_3\le 2.242s-B<.5\), so \(h_3=0\).
Put \(X=\lambda s-y\chi,\ Y=ys-\lambda\chi\).
Then \(rX-LY=B\) while \(X^2-Y^2=s^2-\chi^2\).
We have \(rY-LX=gs-r'\chi>1.17-2.242(.11)>0\).
Consequently
\[
 X=\frac{rB+L\sqrt{B^2-(r^2-L^2)(s^2-\chi^2)}}{r^2-L^2}.
\]
For verification the following ranges follow by using
\(r^2-L^2=3S^2/4.2-3/7\) and (73),(74).

| \(a_1\) | \(s^2-\chi^2\) | \(h_1=RX-\alpha A\) |
|---|---|---|
| \(1/2\) | \(1/4+1/\sqrt2+5/12\) | \((.62,.70)\) |
| \(1/\sqrt2\) | \(7/4\) | \((.57,.65)\) |
| \(\cos(\pi/5)\) | \(2a_1^2-1/4+\sqrt2 a_1\) | \((.51,.57)\) |

Every last product lies strictly between \(1/2\)
and \(1/\sqrt2\). This proves the proposed exclusion
of the **connected \(A_9\)** at the full energy cap,
using only the original farthest vector. The argument
remains subject to source review.


## Adding a singleton to \(A_9\)

This is a separate proposed reduction for rank ten with
a component \(A_9\) and an isolated old wall \(n_f\).
The first quadrilateral of this note was stated to
allow this case. Here we show that the first two
opposites are distinct. No flag condition is imposed.

Write \(v=F(n_f),\ e=v^2\) and use the orientation
\(\sum_{i=1}^5 x_i^2\le(1-e)/2\). Here these are
coordinates in the zero-sum realization of \(A_9\).
By the rank prices at (13), \(e<.227\). A useful lower
bound from the same argument is the following. If
\(c=hp-V\) is any chain opposite with no contact to
\(n_f\), then
\[
       e\ge \min\left\{.14,\
                J\left(\frac1{\sqrt{1+4h^2}}\right)^2\right\}.
                                                               \tag{75}
\]
Indeed for \(e<.14\) the opposite \(c_f\) must be pure:
any outside cost is at least .45, and would require
\(H(e)>.45/.55\). Thus \(c_f=s_fp-\sqrt{1+s_f^2}n_f\)
and \(s_fh\ge.5\) by the product gap.
For an opposite with weight \(\gamma>0\) at \(n_f\)
the shadow similarly gives \(t_f\ge\gamma/h\).
For pure \(c_f\), the actual product that must lie
in the spectrum is
\[
                s_fh-\gamma\sqrt{1+s_f^2}.                \tag{76}
\]

### Possible first ties

Use the same first and second deletions as for the connected
\(A_9\) at (54). Their native norm and affine tests
still apply, with a contact to \(n_f\) only increasing
height and retained costs. The first tie has either
a single native contact at 1 or else an additional simple
contact at 2. In the first case the five was excluded
in *Excluding the terminal five with one other component*.
For a seven or higher at 1, deletion 2 leaves no
possible singleton contact since
\(\cos^2(\pi/7)+.25>1\). With two native contacts
the only possible additional weight on \(n_f\) is
a simple, and the weight at 1 is then a double:
a five would give retained cost \(w+.25\) and
squared height greater than 2.5 on deletion 2,
where \(w=\cos^2(\pi/5)\).

With that double and the singleton contact, the
second axial squared sine is
\(h_2=4(.95+.8\sqrt2)>8.32\). At this endpoint
the components are \(B_3=(n_1,c,n_f)\) and \(A_7\).
Use the first three directions of the latter as in
*Large labels in the first tie of a connected \(A_9\)*.
A distinct bond or double and simple tie gives cosine
below 3.04 by (2), whereas \(\sqrt{1+h_2}>3.05\).
The \(B_3\) permits no cost \(w\) and the pure
terminal-five tie would have negative product magnitude
\[
        \sqrt{(7w/4-1)h_2/3.2}-7\sqrt w/8<0
\]
with \(n_2\). Thus the first tied wall has no
singleton contact in all cases.

Use \(m\) for the effective label, doubled when there are
two native contacts, \(b=\cos^2(\pi/m)\), and
\(f=t_2^2=(9-5/b)/4\). At \(m\ge11\) the earlier
moved proof applies with just one new option because
the dihedral \(H\) at the second endpoint has no
spherical extension. This option is a simple at the
first node of the \(A_7\) with a five at \(n_f\).
Its product magnitude with \(n_2\) must be
\[
      \sqrt{(7/16+w-1)(1/(4(1-b))-1)}-7/16 .
\]
This is positive already at eleven and below .5
throughout since \(f/(1-f)\le160/9\).
Consequently \(m=7,8,9,10\).

### Third walls using the singleton

The proof that the \(2,3\) polygon has four sides and
the third wall \(d\) is perpendicular to \(H\) carries
over. The projected first wall is unchanged, while in
the second projected wall the extra cost at the singleton
only increases the scaling of an actual positive product.
In the exceptional \(I_2(4)\) test, a simple at 1 with
even a further cost \(1/4\) would give \(G\ge1/\sqrt2\).
Use (19),(21),(22) with
\[
 q_0=2k(7-k)\delta^2/7+\gamma^2,\qquad
 C_3=\frac{7+5(1-e)}{7-5(1-e)},\qquad
 t^2\le(C_3^2-1)(1-L^2),
\]
where \(\gamma\) is the weight of \(d\) at \(n_f\)
and \(\delta\) its possible contact at \(3+k\).
Here \(L=2u/\sqrt{3(1-q_0)}\) for \(u=-d\cdot n_2\).
The original weight at 3 is
\(\sqrt{1-q_0}\,R/\sqrt{4.2}-2u/3-(7-k)\delta/7\).

We first exclude \(\gamma>0\). For \(u=0\) put
\(\Gamma=\sqrt{(9b-5)/(28b-21)}\).
The weight at 3 becomes
\(\Gamma\sqrt{1-q_0}-(7-k)\delta/7\).
With a right contact as well, the right weight
is simple at \(k=1,2,5,6\) and \(\gamma=.5\),
or simple at \(1,6\) and \(\gamma=1/\sqrt2\).
Even taking \(\Gamma<1.156\), the result is below
.5 except possibly the simple at 6 with
\(\gamma=.5\). There it is in \((.57,.59)\) at
seven, below .5 otherwise. A zero would leave only a
simple native contact, impossible.

With \(\delta=0\) the following table gives the possible
weights at 3 after the indicated scalings. For the last
column all larger labels give less than .5.
Every interval except the upper left is an open gap.

| \(m\) | \(\gamma=.5\) | \(1/\sqrt2\) | \(\cos(\pi/5)\) | \(\sqrt3/2\) | \(\cos(\pi/7)\) |
|---|---|---|---|---|---|
| 7 | \((1,1.002)\) | \((.813,.820)\) | \((.67,.69)\) | \((.57,.59)\) | \((.5001,.51)\) |
| 8 | \((.82,.85)\) | \((.67,.69)\) | \((.55,.58)\) | \(<.5\) | \(<.5\) |
| 9 | \((.75,.79)\) | \((.62,.65)\) | \((.51,.54)\) | \(<.5\) | \(<.5\) |
| 10 | \((.72,.76)\) | \((.59,.62)\) | \((.5001,.51)\) | \(<.5\) | \(<.5\) |

At the upper left write \(A=-d\cdot n_3\).
The timelike comparison on \(d+A n_3\) would require
\[
 \sqrt{4.2A^2-.75}-\sqrt{2.5A^2+.25}
                          \le\sqrt{A^2-1}.
\]
The bound on the spatial part uses the budget
\(2\sum_{i=1}^5 x_i^2+v^2\le1\). The left side is
above .19 while the right is below .064.

For \(u>0\), (75) on the first wall gives \(e>.025\)
even at the doubled ten. If \(L\ge\sqrt{2/3}\),
substitution at \(t=\sqrt{(C_3^2-1)(1-L^2)}\) in (21)
would give \(\sqrt f>.94\), impossible. Thus \(u=\gamma=.5\)
and \(\delta=0\). Now \(L=2/3\). The same test excludes
seven, and excludes eight when \(e\ge.05\).
The pure label eight has \(e>.094\) by (75).

At the remaining doubled eight \(s_f^2\le H(.05)\).
The height \(\sqrt{.7+.8\sqrt2}\) of the first wall
therefore requires
\(s_f\sqrt{.7+.8\sqrt2}=.5\) by the product gap.
For checking the third wall set
\[
 J_0=\frac1{4(1-b)},\qquad
 (J_0-1+1/3)(4A^2/3-4/7)=(.5+2A/3)^2 .                  \tag{77}
\]
This is the old-wall identity at the corner on \(H,d,n_f\)
and \(n_4,\ldots,n_9\): the projected weights at \(2,3\)
of the last wall are \(.5/\sqrt{.75}, A/\sqrt{.75}\).
Thus \(1.361<A<1.367\) at eight.
With \(h^2=4.2(A+1/3)^2-5/12\) the product (76)
for \(d\) is between .72 and .75, impossible.
At ten (77) gives \(.964<A<.9659\), between
\(\cos(\pi/11)\) and \(\cos(\pi/12)\).

It remains to check nine, with \(1.094<A<1.099\)
from (77), and (75) gives \(e>.087\).
At the same corner \(q'=Cp-V\),
\(C^2=1/(1-f)+h^2/.75,\ Z=V\cdot U_3\) by (22),
so \(C>4.10,\ Z<3.77\).
Project \(n_3\) off all incident normals except \(n_4\).
Its squared height there is \(r_3^2=4A^2/3-4/7\).
The projection is timelike and gives a feasible first
displacement \(\sqrt{3/7}/r_3>.64\) in the detached \(A_6\).
But (52) fails at .64 after multiplying its right side
by \(\sqrt{1-e}\). This excludes all extra contacts
of \(d\) to the singleton.


### Third walls missing the singleton

The tests through the third wall are now unchanged from
the connected \(A_9\). In particular the attached ten fails
using just a projected displacement, so the singleton
does not affect it. At the attached nine use the bounds
on \(V^\sharp,v^\sharp\) there. The same feasible
projection of \(n_3\) gives the displacement .75 in the
first unit dual \(U'\). The time coefficient is
\(C-.75t/7\) and the spatial vector uncenters to
\[
 V^\sharp-.75v^\sharp/7+.75\sqrt{48}\,W_4^\sharp/7 .
\]
Its coordinates are positive and below
\((3.156,3.156,1.48,.803)\) on their support.
Since \(e>.087\), its product with \(x\) is below 3.23.
But \(C-.75t/7-\sqrt{1-.75^2}>3.29\).

For the detached nine and ten use the table following
(51) for the \(q'\) corners. The first available
displacement by the old \(n_3\) projection is
\(\sqrt{3/7}/\sqrt{A^2-4/7}\), above .69 and .70
respectively. These endpoints fail (52) with the
right side multiplied by \(\sqrt{1-e}\), using
\(e>.087,.025\) respectively. For these and the
previous (52) tests the left minus right of the
squared comparison increases in \(C\) with \(Z\)
bounded by the indicated constant.

At seven and eight use the last table before (53).
Now (75) gives \(e>.107,.031\), respectively.
The same (52) test gives the upper displacements
\(\tau<.90,.765\). Thus in the calculation leading
to (53), even before any cost is subtracted,
\[
       \frac{r_3\tau-\sqrt{3/7}}{\sqrt{1-\tau^2}}<.5
\]
at both labels, and the right side is also below
\(A/2\). The new wall must be perpendicular to both
the old \(n_3\) and the third wall. A contact to \(H\)
at the doubled eight is impossible by the same
\(g'<0\) argument there. Consequently
\[
 (g')^2=(1-Q)\frac{r_2^2(3/7)}{A^2-1},
\]
with \(Q\) the cost on the retained \(A_5\) and
the old singleton together. The multiplier is in
\((.418,.425)\) or \((.34,.36)\), respectively.
If \(Q=0\) or \(1/4\), this lies after scaling in
\((1/4,1/2)\). Otherwise \(5/12\le Q<1\) and
the result lies in \((0,1/4)\). Thus the product
gap excludes all first ties for \(A_9+A_1\).


## Adding a singleton to \(A_8\)

Use (75) with the threshold .14 again. The smallest
outside cost is now \(4/9\), and \(H(.14)<4/5\).
Orient so that
\(2\sum_{i=1}^4 x_i^2+e\le1\).
We will use up to four coordinates only. At the first
tie the same deletion tests as for \(A_9+A_1\) apply.
After deletion 1 the retained \(A_7\) allows simple
contacts at \(2,3,4,6,7,8\), with a double possible at
2 or 8. At 4 or 6 the cost \(15/16\) leaves no
singleton contact, and the native diagram would
need a heavy contact at 1, impossible by deletion 2.
A double at 2 together with a contact at 1
gives \(h_1>16\) whereas \(H(9/16)<12\).
A simple at 3 after a double at 1 gives \(h_2>25\)
whereas \(H(9/14)<21\). The other norm, cycle and
affine tests are unchanged. Thus the native weights
are a seven or higher at 1 alone, or a heavy at 1
and a simple at 2. The first terminal five was already
excluded at (13). With the two native weights,
a five at 1 and simple to the old singleton would give
\(h_2>25\) as well. Thus the only possible contact
to that singleton is a simple in addition to a double
at 1 and simple at 2.

### Removing the large first ties

We show that the singleton contact is impossible and
the effective label \(m\) of a first tie is at most ten.
Write \(b=\cos^2(\pi/m)\), doubling as before when the
weight at 2 is simple. At the second endpoint \(q=Cp-V\)
the retained chain \(T=(n_3,\ldots,n_8)\) is \(A_6\).
The following three cases will suffice.

* With the singleton contact,
  \(C^2=1+4(11/12+7\sqrt2/9)>3.011^2\).
  The height squared is \(11/12+7\sqrt2/9\),
  so the singleton shadow gives \(e>.033\).
  The other component is \(B_3\).
* With no such contact \(C^2=7b/(9(1-b))\).
  At eleven \(C>3.00,\ e>.08\) by (75).
* At twelve and above \(C>3.29,\ e>.019\) by (75),
  using the first wall height squared below \(28/9\).
  Thus \(C<(1+.981(9/14))/(1-.981(9/14))<4.43\),
  forcing \(m\le15\).

In the latter two cases the remaining components
are a dihedral without spherical extension and the
old singleton. In each case the first two opposites
in \(T\) must coincide. We include the angular detail
since in the first case using just the maximum mean
in (2) loses a small margin.

For a unit direction in the first two duals of \(T\)
let \(\delta\) be its angle from the second one.
The mean in (2) is \(a=\sqrt{2/35}\cos\delta\),
by the product with the second dual. A feasible
displacement \(\rho\) would require
\[
 C\le\sqrt{1-\rho^2}+
 \sqrt{(1-e)\left[
  \left(\sqrt{9/14}\sqrt{C^2-1}+\rho a\right)^2+
                        \rho^2(1+7a^2)/2\right]}.             \tag{78}
\]
For the first axis alone \(a=1/\sqrt{42}\).
In the second and third cases (78) fails already
at \(\rho=.885\) and \(a=\sqrt{2/35}\).
In the first it fails at \(\rho=.885,\ a=.229\),
and at \(\rho=.895,\ a=\sqrt{2/35}\).
In all three cases it fails for the first axis at
\(\rho=.85\). Each test uses the lower \(C\)
and \(e\) above, with derivative in \(C\) below one.

For distinct opposites, (3) with \(K=\sqrt{5/12}\)
gives a displacement greater than .885. If \(a>.229\)
then \(\delta<.293\). Write \(\theta=\arccos K<.870\).
The two projected spatial directions in (3) have
the constructed direction between them, and make
angles \(\delta_1,\delta_2\) with it bounded by
\(\theta-\delta,\delta\), respectively. Before radial
rescaling the squared displacement \(R\) satisfies
\[
  R\cos\delta_1\cos\delta_2
      \ge \cos(\delta_1+\delta_2).
\]
Thus \(R\ge1-\tan\delta\tan(\theta-\delta)>.895^2\).
Use that the product increases up to \(\theta/2\)
and \(\tan(.293)\tan(.577)<.198\).
If \(R>1\) the actual squared displacement can be
taken to be \(1/R\ge(1+K)/2>.895^2\).
This proves the tie. Its first and second tangents
are below .85 and .895 respectively, and the latter
is below .885 except in the first case.

Let the new common opposite have height \(s\) at
\(q\) and outside cost \(Q\). This cost comes from
the old singleton or from \(B_3\), so below one
it is a single squared contact, or \(1/2,3/4\)
in the \(B_3\) case. Number the native positions
of \(T\) locally starting at 1. There is a native
contact since \(Q<1\).

Two native contacts require a heavy one and a contact
at 1. The squared native norm is at least
\((12/7)(3/4)+(2/7)/\sqrt2>1.48\).
A heavy off 1 costs at least \(5/6\) on deleting 1,
violating the first tangent bound. With the heavy
at 1, a contact beyond 2 costs at least .4 on
deleting 2, in addition to the heavy cost at least
.5. This violates the second tangent bound. If
the other contact is at 2 the squared native norm
is above 2.57, again violating the first bound
since deletion 1 costs at least \(5/12\).

For one simple at \(k\) the squared native norm
is \(k(7-k)/14\). At \(k=1\), total norm above one
and deletion 2 leave only \(Q=\cos^2(\pi/5)\).
At \(k=2\), deletion 1 leaves \(Q=.5\) as the only
possibility. But the two neighbours and the attached
component then give an affine subset: on clearing
these two neighbours and the outside component,
the three contributions on the central node are
\(1/4,1/4,1/2\), using the new wall in the last
branch. At \(k=3,4\) deletion 1 leaves \(Q=.25\)
with only simple bonds, and at \(5,6\) the total
and deletion-1 norm tests conflict.
A heavy off 1 can only be a double at 2 or 6:
the former has an affine star, the latter fails
the total norm test. At 1 a double requires \(Q=.25\)
by the two tests and gives the affine path with
the singleton and the first three native nodes.
At five with \(Q=.25\) the second tangent exceeds .89,
impossible since the first case has no singleton.
Thus for heavy contact \(a\) at 1 we are left
with \(Q=0\). Now
\[
             t_2^2=\frac{12a^2-7}{5a^2}
\]
permits only labels five, seven and eight after
excluding the affine six.

Finally put \(r=-q\cdot n_2=\sqrt{(C^2-1)/(28/9)}\).
The new opposite differs from \(n_2\), which cannot
be added to the retained dihedral or \(B_3\).
The negative product with \(n_2\) in each remaining
case must be
\[
        r\sqrt{12a^2/7+Q-1}-6a/7 .
\]
For the simple and \(Q=\cos^2(\pi/5)\) this is
negative at eleven and in \((0,.25)\) from twelve
through fifteen. For the pure five it is negative
through thirteen and in \((0,.1)\) at fourteen
and fifteen. For the seven it lies in \((0,.49)\)
through fourteen and \((.56,.63)\) at fifteen.
For the eight it lies in \((0,.48)\) through thirteen
and \((.55,.705)\) at fourteen and fifteen.
These bounds follow by monotonicity in \(r\),
using \(r^2=1/(4(1-b))-1\) when there is no
singleton contact. In the first case \(1.60<r<1.62\),
giving a negative product magnitude at five and
values in \((0,.4)\) at seven and eight.
This proves the reduction.


### The polygon at 2 and 3

Thus \(H=(n_1,c)\) is an \(I_2\) of label 7 through 10
for a pure tie, or 4 or 5 for a two-contact tie.
As before use the effective label \(m\) for \(b\).
Set
\[
 f=\frac{16b-9}{7b},\qquad K=\sqrt{4/7},\quad
 B=\sqrt{3/7},\qquad
 C_3=\frac{1+3(1-e)/4}{1-3(1-e)/4}.
\]
The third opposite differs by the deletion test.
For the masses, (75) with \(h^2=16b/9-1\)
or \(h^2=(16a^2+14a-2)/9,\ a=2b-1\),
gives these strict lower bounds.

| \(m\) | 7 | 8 | 9 | 10 |
|---|---|---|---|---|
| pure | .11 | .098 | .09 | .085 |
| two contacts | | .033 | | .026 |

In particular \(C_3<6.43\). In the projected polygon
the first height is \(s=\sqrt{f/(1-f)}<2.54\)
and \(K/\sqrt f>.813\). With \(t,G\) denoting the
other height and the projected product as before,
\(G>1\) implies
\[
    6.43>\frac{s+Gt}{\sqrt{G^2-1}},\qquad
    1/s<G/s\le t-\frac{K}{\sqrt f}\sqrt{1+t^2}
                     <a=.187t-.062 .
\]
Indeed \(t<6.43\) gives the last inequality.
Hence \(t>2.43\), but
\[
         (1+ta)^2-6.43^2(a^2-1/2.54^2)>0 .
\]
Up to \(2.6\) use \(1+ta>1.95,\ a<.425\).
Thereafter the polynomial is convex by two
differentiations and at 4 has value above .9
and derivative between zero and .2. Thus the
quadrilateral follows as before.

By (16), \(G<.705\), so the third wall \(d\)
must be perpendicular to \(H\) by the same projected
product test, with just one case to check.
For the doubled eight, a simple at 1 and no cost
at \(4,\ldots,8,n_f\) gives \(G=1/\sqrt3\).
But the formula just before *The third opposite
is fixed*, with \(b'\ge1/3\) and the present
\(f,K,B\), gives \(t>4.35\). This violates the
intersection bound
\(1+s^2+(t+Gs)^2/(1-G^2)\le C_3^2\).
Thus (21),(22) hold with \(D_3=4\).

Put
\[
 q_0=k(6-k)\delta^2/3+\gamma^2,\qquad
 L=\frac{2u}{\sqrt{3(1-q_0)}},\quad
 R=\sqrt{1+t^2-L^2},\qquad
 A=\frac{\sqrt{1-q_0}}2 R-\frac{2u}3-\frac{(6-k)\delta}6 .
                                                               \tag{79}
\]
Here \(u,A,\delta,\gamma\) are the weights of \(d\)
at \(2,3,3+k,n_f\), with the possible retained
chain contact indexed by \(1\le k\le5\).
We have \(L<1\) and \(t^2\le(C_3^2-1)(1-L^2)\).
Write \(J_0=1/(4(1-b))\). Equivalently the value
of \(A\) is determined by
\[
 W=A+(6-k)\delta/6,\qquad
 \left(J_0-1+\frac{u^2}{1-q_0}\right)
 \left(\frac{W^2}{1-q_0}-\frac7{12}\right)
       =\left(\frac12+\frac{uW}{1-q_0}\right)^2.          \tag{80}
\]
Indeed this is the \(n_2,n_3\) norm and product
identity after projecting both new contacts off
\(4,\ldots,8,n_f\). In particular the first factor
is \(r_2^2=(-q'\cdot n_2)^2\) at the corner \(q'\)
of (22).


### Screening the third weights

Put \(z=J_0-1\), so the positive root of (80) is
\[
           W=\frac{u+\sqrt{(1+7z/3)(u^2+(1-q_0)z)}}{2z}.
                                                               \tag{81}
\]
First take \(u=0\). With no outside contact the
weight at 3 is
\(\Gamma=\sqrt{7/12+1/(4z)}\), in the successive
intervals \((1.159,1.161),(.967,.969),(.895,.898),
(.858,.860)\). Only the seven is possible.
For an extra chain contact only, the four kinds of
corrected values are given by the display after
the \(\Gamma\) table in *A corner containing \(I_2\)*,
now for these same four intervals. None is a label.
In particular \(\Gamma/\sqrt3-1/6>.502\) at seven,
and the closest value to .5 from below at the other
labels is at most .46.

For an extra singleton contact alone multiply
\(\Gamma\) by \(\sin(\pi/l)\) for its label \(l\).
At seven the values for \(l=3,4,5,6,7\) lie in
\((1,1.006),(.819,.822),(.680,.684),(.57,.59),(.502,.505)\),
then below .5. At eight through ten \(l=3\) gives
\((.83,.85),(.77,.79),(.74,.75)\), respectively.
For these three effective labels \(l=4,5\)
always gives \((.50,.69)\) and \(l\ge6\) gives less
than .5. At the possible \(A\) above one, use
\(d+A n_3\) as for the singleton contact in \(A_9+A_1\).
The necessary inequality
\[
         \sqrt{4A^2-.75}-\sqrt{2.5A^2+.25}
                                     \le\sqrt{A^2-1}
\]
fails throughout \(1<A<1.006\).

With both extra contacts, \(\delta=.5\) and either
\(\gamma=.5,\ k=1,2,4,5\), or
\(\gamma=1/\sqrt2,\ k=1,5\).
For the latter pair (81) gives a negative result
after correction at 1 and a value in \((0,.5)\)
at 5. In the former four cases the only corrected
value reaching .5 is at seven and \(k=5\), in
\((.58,.60)\). Zero is impossible there and in the
other three positions by the all-simple test.

Now take \(u>0\). At the upper cap on \(t\), (21)
requires
\[
 \sqrt f\ge
 \frac{K C_3+B L/\sqrt{1-L^2}}{\sqrt{C_3^2-1}}.
\]
For clarity, using the mass table above excludes
\(L\ge.87\) in every case. It excludes \(L\ge\sqrt{2/3}\)
except at the doubled ten, \(L\ge K\) up to nine,
\(L\ge2/3\) at the pure eight, and every positive
\(L\) at seven since then \(L\ge1/\sqrt3\).
The admissible values of \(q_0\) with \(u>0\)
are therefore only \(0,.25,5/12,.5\), the last three
with \(u=.5\). At ten and \(q_0=.5,.25\), respectively,
(81) gives \(.84<A<.86,\ .971<A<.972\).
These are gaps, the latter between labels thirteen and
fourteen.

At ten and \(q_0=5/12\), (81) gives
\(W=7/12+1/(2z)\). At \(k=1\) we have \(0<A<.5\).
At \(k=5\), \(A=\cos(\pi/5)\).
Write \(q'=Cp-V,\ Z=V\cdot U_3\), and let
\(D=tp-v\) be the normalized projection of \(d\)
as in (79). Substitution in (21),(22) gives
\[
       4.14<C<4.17,\quad Z<3.71,\quad
       3.12<t<3.17,\quad v\cdot U_3>3.17 .
\]
At \(q'\) the new chain is \(4,\ldots,8,d\),
with first unit dual
\(U=(\sqrt{35}\,W_4+D)/6\), where \(W_4\)
is the first unit dual on \(4,\ldots,8\).
The projection of \(n_3\) off the incident normals
except \(n_4\) gives available displacement
\[
 \frac{-U\cdot n_3}{-q'\cdot n_3}
   =\frac{(6+2A)/(7\sqrt{12/7})}
                   {\sqrt{12 W^2/7-7/12}}>.91 .
\]
Set \(\tau=.91,\ C_*=C-\tau t/6>3.65,\ 
Z_*=Z-\tau v\cdot U_3/6<3.24\).
The four-coordinate comparison at this displacement
would give
\[
 2(C_*-\sqrt{1-\tau^2})^2\le
 (1-e)\left(C_*^2-1+\tau^2/36+Z_*^2/2+
              2\tau Z_*\sqrt{3/20}+1.3\tau^2\right).
\]
Here the coefficient \(\sqrt{35}/6\) was enlarged
to one. Already \(C_*=3.65,\ Z_*=3.24,\ e=.026\)
violates the inequality, and the difference increases
with \(C_*\).

At ten and \(q_0=0,\ u=.5\), we have
\(1.077<A<1.078,\ 2.69<t<2.71\).
In fact \(e\ge .05\). Otherwise even the doubled
first wall has \(s_fh\le\sqrt{H(.05)}h<1/\sqrt2\),
hence \(s_f h=.5\). The pure case was already
excluded at this mass. But then the doubled case
gives \(.905<s_ft<.915\) contrary to the product
gap for \(d\). Use \(A d+n_3\) now, requiring
\[
 A\sqrt{4(A+1/3)^2-2/3}-\sqrt{A^2-1}
 \le\sqrt{(1-e)(2(A^2+A/2)^2+(A^2-.5)^2+.25)}.
\]
The left side exceeds 2.50 and the right side is
below 2.49. This finishes the screening.


### Fourth walls on the detached chain

At the remaining corners \(q'=Cp-V\) the chain
\(4,\ldots,8\) is detached. Use a plus sign on a row
if \(q_0=.25\), so \(d,n_f\) form an \(A_2\).
Otherwise they are separate singletons. We have
\[
 \begin{split}
 r_2^2&=z+u^2/(1-q_0),\qquad
 r_3^2=A^2/(1-q_0)-7/12,\qquad Z=4r_2/3+2r_3,\\
 C^2&=1/(1-f)+(4(A+2u/3)^2-1+q_0+4u^2/3)/(1-q_0).
 \end{split}                                               \tag{82}
\]
The formula for \(Z\) uses that \(n_1\) is still
incident. For the plus row at eight we can use \(e>.062\).
Indeed lower mass would imply \(s_f h=.5\) by
\(h^2=11/12+7\sqrt2/9-.25\) and
\(H(.062)h^2<.5\). With
\(T=\sqrt{4(A+1/3)^2-5/12}\),
the product \(s_f T-\sqrt{1+s_f^2}/2\) would be
in \((.71,.75)\), a gap.

Here are bounds by (81),(82). For each last column
substitute the indicated endpoint into
\[
 2(C-\sqrt{1-\tau^2})^2\le
 (1-e)(C^2-1+Z^2/2+2\tau Z\sqrt{3/20}+1.3\tau^2).
                                                               \tag{83}
\]
This is the uncentered comparison for the first
displacement on the detached chain. The indicated
endpoint fails and the difference increases with \(C\).
For the narrow bounds one can use
\(.9396926<\cos(\pi/9)<.9396927\) and
\(.9009688<\cos(\pi/7)<.9009689\).

| \(m\) | \(u\) | \(A\) | lower \(C\) | upper \(Z\) | upper \(\tau\) |
|---|---|---|---|---|---|
| 7 | 0 | \((1.159,1.161)\) | 2.78 | 2.52 | .93 |
| 8 | .5 | \((1.47965,1.47968)\) | 4.1248 | 3.8392 | .863 |
| \(8+\) | .5 | \((1.369,1.372)\) | 4.40 | 4.14 | .78 |
| 9 | .5 | \((1.2094,1.2100)\) | 3.835 | 3.45 | .85 |
| \(9+\) | .5 | \((1.102,1.103)\) | 4.03 | 3.66 | .85 |
| 10 | \(1/\sqrt2\) | \((1.20127,1.20130)\) | 4.2690 | 3.7952 | .85 |

Let \(d'\) have height \(s\) at \(q'\) and tangent
\(\tau\) in that first direction. Write \(P\) for
its cost on \(H\), \(\xi,\eta\) for its weights
at \(d,n_f\), respectively, and \(\delta'\) for
a possible weight at position \(k\) in \(5,\ldots,8\).
Put
\[
 \begin{split}
  Q&=2k(5-k)(\delta')^2/5,\qquad L_0=\sqrt{5/12},\\
  E&=1-P-Q-
    \begin{cases}
     \xi^2+\eta^2 &\text{ordinary},\\
     4(\xi^2+\eta^2)/3 &\text{plus},
    \end{cases}
  &D&=\begin{cases}\xi&\text{ordinary},\\
         (4\xi+2\eta)/3 &\text{plus}.
         \end{cases}
 \end{split}
\]
At a plus only one of \(\xi,\eta\) can be positive.
Then \(s=\sqrt E\,\tau/\sqrt{1-\tau^2}\).
The products with \(n_3,n_2,n_4\) respectively give
\[
 \begin{split}
 g&=r_3s-L_0\sqrt{s^2+E}-AD,\\
 g'&=r_2s-uD-P_2,\\
 A'&=\sqrt{.6(s^2+E)}-(5-k)\delta'/5.
 \end{split}                                                 \tag{84}
\]
Here \(P_2=0\) unless \(H\) is a dihedral of label
\(l=4,5\) with a simple contact. In that event
\(P=1/(4\sin^2(\pi/l))\) and \(P_2=1/(4(1-\cos(\pi/l)))\).
These are distinct walls since \(A>1,\ J_0>1\).

For \(7,9,9+,10\), the first two terms of \(g\)
sum to less than \(.46,.31,.43,.29\), respectively,
times \(\sqrt E\) by (83). Thus \(D=g=0\).
At \(9+\) even the smallest subtraction \(A/3\)
is greater than \(.43\sqrt{2/3}\).
At ten a positive \(P\) would now give \(g'<0\)
since \(s=\sqrt E L_0/\sqrt{r_3^2-L_0^2}\).
Thus \(P=0\) in all four rows.

At \(8+\) the bound on those two terms is
\(.705\sqrt E\), and at eight it is
\(.89\sqrt E\). A positive \(P\) at \(8+\)
gives \(g<.5\) and \(g'<.5\). Then \(g=g'=0\).
Also \(D=0\) since a further cost \(1/3\)
would make \(g<0\). Now \(s<.38\), too small
for \(g'=0\).
At eight \(P>0\) gives \(g'<.5\) and \(D=0\)
again by the same subtractions. Hence
\(s=P_2/r_2\in(.87,.88)\), requiring \(E=.25,.5\)
by the tangent bound. But \(0<g<.5\) at both costs.
This proves \(P=0\) throughout.

At \(8+\) positive \(D\) now requires
\(\xi=0,\ \eta=.5,\ g=0\) by the same upper bound.
Indeed the next possible subtraction \(2A/(3\sqrt2)\)
already exceeds \(.705/\sqrt3\).
Then \(E=2/3\), since any further contact costs
at least .4, and \(s\) is determined by
\[
 s=\frac{r_3 b'+L_0\sqrt{(b')^2+(r_3^2-L_0^2)E}}
               {r_3^2-L_0^2},\qquad b'=g+AD .             \tag{85}
\]
This gives \(.72<g'<.77\), impossible.
At eight positive \(D\) requires
\(\xi=.5,\ g=0,\ E=.75\), since the upper bound
\(.89\sqrt E\) must be at least \(A/2\).
Keep this latter possibility.

### The fourth weight and remaining heights

First suppose \(D=g=0\). Then
\[
 (g')^2=E\frac{(5/12)r_2^2}{r_3^2-5/12},\qquad
 \Gamma'=\sqrt{.6(1+(5/12)/(r_3^2-5/12))},\qquad
 A'=\Gamma'\sqrt E-(5-k)\delta'/5 .
\]
The multiplier in \((g')^2\) for \(7,8,8+\) lies
in \((.394,.399),(.334,.337),(.286,.291)\),
respectively. For \(E=1\) it gives a gap.
The first two rows allow \(E=.75\), another gap.
All other values of \(E\) are at most .6 and
give a product strictly between zero and .5.

For nine and ten we have \(1.067<\Gamma'<1.081\),
and for \(9+\) we have \(1<\Gamma'<1.004\).
On the ordinary rows a singleton contact alone
would give \(\Gamma'\sin(\pi/l)\), which lies
in \((.924,.94)\) at \(l=3\), \((.75,.77)\)
at four, \((.53,.64)\) at five and six, then
below .5. For the three, use
\(\Gamma'<1.080\), so the value is below .936
and in particular below \(\cos(\pi/9)\).
On all three rows the possible chain costs
\(.4,.6,.8\) correspond respectively to simple
end, simple inner and double end contacts.
Their uncorrected values are
\(\Gamma'\sqrt{.6},\Gamma'\sqrt{.4},\Gamma'\sqrt{.2}\)
and the subtractions are
\(\{.1,.4\},\{.2,.3\},\{\sqrt2/10,2\sqrt2/5\}\).
These give negative values or gaps. With both costs
only the simple end and inner contacts remain,
with \(E=.35,.15\) or at an end also \(E=.1\).
Again the same subtractions give only negative
values or gaps. Consequently all three rows require
\(E=1\).

There remain the possibilities with \(g>0\)
at eight and \(8+\), and with \(\xi=.5\) at eight.
At \(8+\) we need \(g=.5\), and \(E=.6,1\).
At eight and \(g\ge1/\sqrt2\), the bound
\(.89\sqrt E\) requires \(E=.75,1\). For \(g=.5\)
it gives \(E>.315\). The following intervals from
(85) exclude all remaining nonzero chain costs
and two isolated singleton costs. They bound
the root in the last line of (84), before subtraction.

| row | \(E\) | root | subtraction |
|---|---|---|---|
| \(8+\) | .6 | \((.928,.938)\) | .1 or .4 |
| 8 | .6 | \((1.018,1.023)\) | .1 or .4 |
| 8 | .4 | \((.91,.917)\) | .2 or .3 |
| 8 | .35 | \((.88,.89)\) | .1 or .4 |
| 8 | .5 | \((.967,.970)\) | 0 |
| 8 | \(1-\cos^2(\pi/5)\) | \((.87,.89)\) | 0 |

Thus the \(A_4\) on \(5,\ldots,8\) is always
detached at the next vertex. Write
\(a=s/\sqrt E,\ \lambda=\sqrt{1+a^2}\). Here
are bounds from (85), also using (83) for the
upper end of the first row. At eight, \(g=.5\)
gives the first two intervals according to
\(E=1,.75\). For \(g\ge1/\sqrt2\) or positive
\(\xi\) use \(b'\ge1/\sqrt2\) and the last interval.

| row | \(a\) |
|---|---|
| 8 | \((1.1837,1.185),\ (1.28,1.30),\ (1.44,1.72)\) |
| \(8+\) | \((1.02,1.04)\) |
| 9 | \((.945,.952)\) |
| \(9+\) | \((.81,.83)\) |
| 10 | \((.9695,.9700)\) |


### A direction-independent comparison in the last five coordinates

The new vertex is \(q''=\lambda q'-a U_4\), where
\(U_4\) is the first unit dual on \(4,\ldots,8\).
Indeed \(d'\) projected off the other retained
components and normalized is \(a q'-\lambda U_4\).
In the old coordinates the spatial part of \(q''\)
uncenters to
\[
        w=\lambda V^\sharp+a(1,1,1,6)/\sqrt{30}
\]
supported on the first four coordinates. Write \(y=a/\lambda\).
Then \(|w|^2=\lambda^2 M\), \(\sum w_i=\lambda S\), where
\[
      M=C^2-1+Z^2/2+2y Z\sqrt{3/20}+1.3y^2,\qquad
      S=\sqrt{9/2}\, Z+9y/\sqrt{30}.
\]

Split the old \(x\) on the chain as \((X,Y)\) in four
and five coordinates. If \(l=\sum X_i\), the last five
have mean \(-l/5\). Write \(Y_0\) for their centered
part. Convex combination of the two energy bounds gives
\[
 (1-\theta)|X|^2+\theta(l^2/5+|Y_0|^2)
                    \le(1-e)/2,\qquad 0<\theta\le1/2 .
\]
Take any unit direction \(U\) on the detached \(A_4\),
hence centered on those last five. If \(q''-\rho U\)
is feasible, use \(F\) and Cauchy in this weighted
norm, splitting off the mean in the first four coordinates,
and divide by \(\lambda^2\). We obtain
\[
 \begin{split}
  \left(C-\sqrt{(1-\rho^2)(1-y^2)}\right)^2
   &\le\frac{1-e}{2}\left(
       \frac{M}{1-\theta}
       -\left(\frac1{1-\theta}-\frac1{1-\theta/5}\right)
                         \frac{S^2}4
       +\frac{\rho^2(1-y^2)}{\theta}\right).
 \end{split}                                                  \tag{86}
\]
In particular no light assumption about coordinate
five has been made.

Use \(\rho=.871,\ \theta=.17\). The inequality
fails in all five rows. Here are lower bounds on the
difference of the two sides, using (82)'s table bounds
on \(C,Z\), the indicated lower \(y\), and the preceding
mass bounds.

| row | lower \(y\) | lower difference |
|---|---|---|
| 8 | .7637 | .01 |
| \(8+\) | .713 | .2 |
| 9 | .686 | .15 |
| \(9+\) | .628 | .15 |
| 10 | .696 | .03 |

The difference increases in \(C\) and decreases in \(Z\),
directly by the two coefficients in (86). It also
increases in \(y\). Indeed the derivative of the
parenthesis on the right is negative for \(y\ge.628\),
\(Z\le4.14\), as is seen at these endpoints since
the derivative decreases in \(y\) and increases in \(Z\).

Adjacent duals in \(A_4\) have correlation at least
\(\sqrt{3/8}\). Hence (3) would give a displacement
exceeding .871 if **any** two adjacent opposites
differed. Consequently all four must tie.

### The last tie

Write \(W_0\) for the cost outside \(A_4\) of this
new common wall. Deleting any of the four nodes
requires the remaining cost below one. Outside we
have \(H\) and either three singletons or an \(A_2\)
and a singleton. This follows from the fourth weights
just obtained, since the retained chain is detached.
The outside cost below one can have no value
in \((.2,.25),(.4,.5),(.6,.625)\). Indeed \(H\)
contributes at least .5 when contacted, with next
possible cost above .7. A singleton contributes a
squared label and an \(A_2\) contributes \(4/3\)
times a squared label. Sums of two nonzero costs
below .625 can only be .5 or \(7/12\).

There is at least one native contact. A simple alone
at an end or inside would require \(W_0\) in the
third or second of these gaps by total and retained
norms. A double at an end needs the first gap, and
a double inside gives an affine star. Higher interior
weights fail a deletion. Thus with a single contact
only the terminal five remains, by the retained
three-node norm \(3\cos^2(\pi/l)/2<1\).
With two contacts they must be at opposite ends,
by the cycle test. Two simples are affine and
deleting either inner node allows only a simple
and a double. Both surviving possibilities have
\(W_0=0\).

The old \(n_4\) has height \(a\sqrt{.6}\) at \(q''\).
It differs from this common wall since it contacts
the retained \(d'\) with weight \(A'>1\) by (84)
and the remaining heights. Let \(b_1,b_4\)
be the common wall's weights at the two ends,
starting with the end adjacent to \(n_4\). Its
product magnitude with \(n_4\) must equal
\[
      a\sqrt{.6}\sqrt{1.6(b_1^2+b_4^2)+.8 b_1 b_4-1}
                            -(4b_1+b_4)/5 .
\]
For a terminal five the result is negative at
the first end, and at the other end below .5
with zero requiring \(.960<a<.963\).
For the simple and double it is again below .5,
with zero requiring \(1.004<a<1.008\) or
\(1.234<a<1.239\), according to the order.
All three intervals miss the preceding height table.

This completes the proposed exclusion of first ties
for \(A_8+A_1\).


## The distinct first pair with a singleton

Work on \(A_{N-1}+A_1\), \(N=9,10\), with the
same light orientation and \(e=F(n_f)^2\) as before.
The opposites \(c_1,c_2\) differ by the preceding results.
The \(1,2\) polygon is a quadrilateral also at \(N=9\),
since \(K=\sqrt{7/16},\ z\ge\sqrt{5/14}\) still
give the first arctangent test of this note.
Write \(q=Cp-V\) for the opposite corner. We have
\(C\le4.6\), and \(C\le13/3\) for \(N=10\).

Here we prove that the **actual** first pair is
orthogonal in both dimensions. Moreover if they miss
the retained chain \(T=(3,\ldots,N-1)\), they each
have only their own native weight, at most one can
touch \(n_f\), and \(C<3.04\) at \(N=9\).
At \(N=10\) the corresponding result with \(3.06\)
has already been proved. With a retained contact,
the actual orthogonality follows immediately since
the projected product magnitude \(G\) is below .63
by (16), whereas an actual positive product would
give at least \(.5/\sqrt{1-3/7}>.66\).

### When the retained \(A_6\) is detached

Take \(N=9\), neither wall touching \(T\), and suppose
\(C\ge3.04\). Use the notation \(r_i=-q\cdot n_i\),
\(S^2=C^2-1\). Projection off \(n_f\) and normalization
give two unit normals of the form in (41). The
normalized first weight at 1, denoted \(a\), exceeds
one by deletion 2. Write \(v=a^2-1\).
The normalized height of the first wall is
\(\sqrt{v+D^2}\) with
\[
       D=\sqrt{28/9}\,(a/2+A),
\]
where \(A\) is its normalized weight at 2.
The other height is at least \(D/\sqrt v\) by
(41), or directly by moving the \(b\)-term in that
formula. Indeed for \(0\le b<1\) its radicand
is at least \(v+b^2\).
Also \(r_1^2\ge v\) by the projection norm of \(n_1\)
at \(q\), because the other normalized weight at
1 and \(G\) are nonnegative.

Use (78), replacing its bracket by
\[
 \frac12\left[S^2+\frac27(S^2-r_1^2)+
      2\rho b_0\sqrt{18/7}\sqrt{S^2-r_1^2}
                     +\rho^2(1+9b_0^2)\right] .          \tag{87}
\]
Here \(b_0\) is the direction mean called \(a\)
in (78). This simply retains \(V\cdot U_2=\sqrt{S^2-r_1^2}\)
in uncentering. As before this comparison forces
the first two directions in \(T\) to tie. We include
the numerical details as the two coordinates at
the beginning of the chain are both used.

* If \(A>0\), then \(A\ge.5\) and
  \(C^2\ge1+v+D^2+D^2/v\).
  For \(v\ge3\), already \(1+v+D^2\ge11\).
  Below three, \(D^2\ge(28/9)(1+5v/12)\)
  by \(\sqrt{1+v}\ge1+v/3\).
  Substitution and AM–GM give \(C>3.27\).
  Use this lower endpoint and \(r_1=e=0\) in
  (87).
* If \(A=0\), either \(e>.033\) or the original
  first height \(h\) is at least \((1-e)/(4\sqrt e)\)
  by (75) or the singleton shadow. Hence
  \[
       r_1^2\ge \tfrac9{16}(1+(1-e)^2/(16e))-1 .
  \]
  At \(C=3.04\) use the following respective lower
  bounds on \((e,r_1^2)\):
  \((.033,0),(.022,.55),(.014,1.08),(0,1.99)\).

In each line (78) with bracket (87) fails at
\((\rho,b_0)=(.885,.229),(.895,\sqrt{2/35})\).
For larger \(C\) use the upper estimate replacing
the square root in the cross term of (87) by \(S\),
keeping the subtraction \(r_1^2/7\). The resulting
right side still fails these tests, with derivative
below one. The angular argument at (78) now gives
the tie. The same bounds give first tangent below
.85 and second below .89, using the actual axis
means \(1/\sqrt{42},\sqrt{2/35}\), respectively.

### Checking the tie in the detached \(A_6\)

At \(q\) the exterior has rank three. For a new
common wall on this \(A_6\), its exterior cost \(Q\)
is below \(3/4\). Thus in addition to the costs in
the proof of (78), we need consider
\(1/3,3/8,7/12,2/3,(5+\sqrt5)/10\).
The two-native-contact exclusions there still apply.
For one native simple the extra costs \(1/3,3/8,7/12\)
are all simple and cannot give a nonspherical diagram
without an affine subset. The two larger costs are
possible only with a simple at 1. A double at 1
and cost \(1/3\) or \(3/8\) still gives the same
affine path through the first three native nodes
using the exterior contact. The five at 1 with
\(Q\ge1/4\) gives second tangent greater than
.89. The other heavy exclusions are unchanged.
Accordingly the common wall has just one native
weight \(\beta\) at 1, and
\[
 \begin{array}{c|c}
  \beta & Q\\ \hline
  .5 & \cos^2(\pi/5),\ 2/3,\ (5+\sqrt5)/10\\
  \cos(\pi/l),\ l=5,7,8 & 0 .
 \end{array}
\]
Write \(s=\sqrt{12\beta^2/7+Q-1}\).
The negative products with the old \(n_1,n_2\) are
\[
                 sr_1-B_1,\qquad sr_2-6\beta/7-B_2,
                                                               \tag{88}
\]
where \(B_i\) are the common spatial contributions
on the exterior \(c_1,c_2,n_f\), computed by its
inverse Gram. We use
\[
        20.16\ge S^2=(16r_1^2+28r_1r_2+28r_2^2)/9 .
                                                               \tag{89}
\]
The new wall differs from \(n_1\) by native support.

First allow equality with \(n_2\), requiring
\(\beta=.5,\ r_2=s\). Here \(n_2\) has a contact to
\(c_2\) since without it \(c_2\) would close 1
as well. It has no contact to \(n_f\) and can have
only one contact to the exterior by the costs in
the table. For \(Q=2/3\) the contact is double
on an \(A_2\), impossible by the affine star on
\(n_2,n_1,n_3,c_2\). For \(Q=\cos^2(\pi/5)\)
it is a five on a singleton, and for the remaining
cost it is simple on an \(I_2(5)\).
The old identity is \(r_1r_2=.5+B_1\).
If \(B_1=0\), (89) gives \(C<3.04\) in both cases.
A positive \(B_1\) is at least \(\cos(\pi/5)/2\)
on the singleton or \(1/(4(1-\cos^2(\pi/5)))\)
on the dihedral, since \(n_1\) misses \(n_f\)
and its contact at \(c_1\) is at least one if
that wall misses \(n_f\). These violate (89).

Now take a different wall. For \(Q=\cos^2(\pi/5)\)
a positive \(B_2\) is at least \(\cos(\pi/5)/2\)
and violates (89). With \(B_2=0\), a positive
\(B_1\) comes from \(c_1\) as an isolated singleton,
so \(B_1\ge\cos(\pi/5)\). Thus in either case
\(sr_1\ge.5,\ sr_2\ge3/7\), again violating
(89). The same bounds at the pure five, with
\(sr_2\ge6\cos(\pi/5)/7\), violate (89) too.

For the remaining two positive costs the exterior
contact is a double on \(A_2\) or a simple on
\(I_2(5)\). If \(B_2>0\), its minimum
is \(1/(3\sqrt2)\) or
\(\cos(\pi/5)/(4(1-\cos^2(\pi/5)))\), respectively.
In the latter case \(r_2\) alone contradicts (89).
In the former, both \(r_i\) must be positive, with
\(sr_1\ge1/(3\sqrt2)\). Substituting in (89)
gives a contradiction. If \(B_2=0\), the contacted
component must consist of \(c_1,n_f\) since \(n_2\)
contacts \(c_2\). At \(q\) the length of the old
\(n_1\) projection on that component is at least
\(r_1\), because its other contact to \(c_2\)
is below one. Hence \(B_1\) is at least
\(r_1/\sqrt6\) or \(r_1\cos(\pi/5)/(2\sin(\pi/5))\),
respectively. Both exceed \(sr_1\).

### The pure seven and eight

Put \(X=sr_1\ge.5,\ Y=sr_2-6\beta/7\ge0\).
If \(X\ge1/\sqrt2\), the second tangent
\(\rho=\sqrt{(12\beta^2-7)/(5\beta^2)}\) violates
(78) with the exact bracket (87), even at \(e=0\).
Here use \(b_0=\sqrt{2/35}\) and the lower endpoints
\(X=1/\sqrt2,\ Y=0\) in (89). For clarity at seven
these give \(C>3.51,\ r_1>1.129\), and at eight
\(C>3.29,\ r_1>1.038\). Substitution at these lower
bounds suffices. The right side decreases in \(r_1\)
and has derivative below one in \(C\) at fixed lower
\(r_1\). The case \(Y\ge.5\) gives \(C>4\)
and fails even with \(r_1=e=0\).

Thus \(X=.5,\ Y=0\). At eight (89) then gives
\(C<3.04\). At seven \(r_1r_2<1\).
We can exclude the remaining case using the old
off-diagonal product alone. In the two normalized
normals of (41), use \(a,A\) as above and \(b,B_0\)
for the normalized weights at 1 and 2 of the second.
With \(d=1-G^2\),
\[
 \begin{split}
 1+r_1^2&=b^2+(a+Gb)^2/d,\\
 4/7+r_2^2&=A^2+(B_0+GA)^2/d,\\
 r_1r_2-.5&=a A+b(B_0+GA)+
          (a+Gb)G(B_0+GA)/d .
 \end{split}
\]
The last equality can also be read as
\(b B_0+(a+Gb)(A+GB_0)/d\).
Since \(a>1,\ B_0\ge.5\), a positive \(A\)
is impossible. With \(A=0\) a positive \(b\)
would contribute at least
\(b\sqrt{4/7+r_2^2}\) by the last formula,
again too large. Thus \(A=b=0\), and
\[
 G=\frac{r_1 r_2-.5}{\sqrt{(1+r_1^2)(4/7+r_2^2)}}
                         \in(0,1/3),
\]
contrary to the projected product gap.
This proves \(C<3.04\) for a detached \(A_6\).

Return to the angle test in *Reading the other three
angles*. Here take \(K=\sqrt{7/16},\ C=3.04\)
and replace \(1/6\) by \((1-K)/2\),
\(L\) by \((1-K)(1+C^2)/2-1\).
The final quadratic, with \(\sqrt{5/9},2/3\)
replaced by \(\sqrt{1-K^2},K\), still has positive
constant and negative discriminant. The \(G\)
test is unchanged. This proves the asserted actual
orthogonality, endpoint restrictions and absence
of a shared singleton contact.


## Distinct detached pairs with finite second weight

Continue with \(N=9,10\), assuming both first
opposites miss the remaining chain and the second
also misses \(n_f\). We allow the first to have a
weight \(\gamma\) there. Under these hypotheses
the native second weight must be dotted.

Use \(P=(N-2)/(2(N-1))\), \(D_i=2i(N-i)/N\),
\(\mu=\sqrt{1-\gamma^2}\). By the first quadrilateral,
\[
 c_1=\mu(Hp-\alpha\omega_1)-\gamma n_f,\qquad
 c_2=S p-\beta\omega_2,\qquad
 f=\frac{S^2}{1+S^2},\quad S^2=D_2\beta^2-1,\quad
 H^2=\frac P{f-P}.
\]
At finite \(\beta\), three, four and six are excluded
as before. For five the projection through the next
two nodes requires
\(S-\sqrt{5/4}\,\beta\le\sqrt{.552(1-1.5\beta^2)}\),
impossible even at \(N=9\). From ten upwards use
\[
        S-\sqrt{1.5(1-e)}\,\beta\le\sqrt{.393(1-\beta^2)}.
\]
This is the heavy pair comparison, now with the
light budget. Here \(e>.026\) from (75), since
\(S^2<2.2\). At \(N=9\) this inequality fails
at ten and the difference increases with \(\beta\).
It also fails for \(N=10\).

At seven through nine we have \(H<1.63\), so
\(\gamma=0,.5,1/\sqrt2\) by
\(\gamma\le\mu H\sqrt{T(.227)}\). We have \(e>.03\)
by (75) for \(c_2\). At seven for \(N=9\),
in fact \(e>.069\). Otherwise \(c_f\) is pure,
and \(s_f S=.5\) since \(H(.069)S^2<.5\),
where \(H(\cdot)\) is the energy function.
But with \(1.234<S<1.237,\ 1.618<H<1.625\),
\[
         s_f\mu H-\gamma\sqrt{1+s_f^2}
\]
is respectively in \((.64,.67),(.01,.05)\)
or negative, impossible.

### A common argument for the two lengths

At the new vertex \(q=Cp-V\) on \(n_2,c_2,c_1,n_f\)
and \(4,\ldots,N-1\), put
\(M=N-3,\ J_0=1/(4(1-\beta^2)),\ Z=V\cdot U_3\).
The formulas from *A corner containing \(I_2\)*
hold after normalization at \(n_f\):
\[
 \begin{split}
 C^2&=1+H^2+4J_0S^2,\qquad
 r_3^2=J_0-(M+1)/(2M),\qquad r_1r_3=J_0,\\
 Z&=(2M r_1/N+D_3 r_3)/\sqrt{D_3}.
 \end{split}
\]
Any wall \(d\) closing the first direction of
\(4,\ldots,N-1\) misses the dihedral on \(n_2,c_2\).
Thus, as before, \(d\ne n_3\).
For \(N=10\) use the previous bounds on \(C,Z,\tau\)
in that argument. For \(N=9\) the following bounds
use (83), with \(e>.069\) at seven and \(e>.03\)
at the other two.

| second label | lower \(C\) | upper \(Z\) | upper \(\tau\) |
|---|---|---|---|
| 7 | 3.42 | 2.76 | .90 |
| 8 | 3.82 | 3.20 | .85 |
| 9 | 4.25 | 3.65 | .77 |

In all cases \((r_3\tau-\sqrt{(M-1)/(2M)})/\sqrt{1-\tau^2}<.5\).
This bounds the product with \(n_3\) from above,
so it vanishes. Hence
\[
 y=\frac{\tau}{\sqrt{1-\tau^2}},\qquad
 y^2=\frac{M-1}{2M(J_0-1)},\qquad
 \Gamma^2=\frac{M}{2(M-1)}+\frac1{4(J_0-1)}.
\]
If \(d\) has cost \(P_0\) at \(c_1,n_f\)
and a possible chain weight \(\delta\) at
position \(k\) on \(5,\ldots,N-1\), we require
\[
 A=-d\cdot n_4=
 \Gamma\sqrt{1-P_0-Q}-\frac{M-1-k}{M-1}\delta,\qquad
 Q=\frac{2k(M-1-k)}{M-1}\delta^2.                      \tag{90}
\]

Here is the small label check. The bounds on \(\Gamma\)
for \(M=6\) are \((1.166,1.168),(.976,.977),(.905,.906)\).
For \(M=7\) use \((1.159,1.161),(.967,.969),(.895,.898)\)
as before. On \(c_1,n_f\) use either two singletons
or \(I_2(3),I_2(4)\). Thus the possible positive
costs below one lie in
\[
   .25,\ 1/3,\ .5,\ \cos^2(\pi/5),\ 2/3,\ .75,\
   \cos^2(\pi/7),\quad [\cos^2(\pi/8),1).
\]
If \(Q=0\), costs starting at \(\cos^2(\pi/8)\)
give \(0<A<.5\). For the others the following intervals
bound the scaled values at seven and at eight through
nine. Only the top left value reaches one.

| \(P_0\) | seven | eight and nine |
|---|---|---|
| .25 | \((1,1.012)\) | \((.77,.85)\) |
| \(1/3\) | \((.946,.949)\) or \((.952,.954)\) | \((.72,.80)\) |
| .5 | \((.819,.827)\) | \((.63,.70)\) |
| \(\cos^2(\pi/5),2/3\) | \((.66,.69)\) | \((.51,.58)\) |
| .75 | \((.57,.59)\) | \(<.5\) |
| \(\cos^2(\pi/7)\) | \((.502,.508)\) | \(<.5\) |

For the top right entry separate eight, in \((.83,.85)\),
and nine, in \((.77,.79)\). For \(P_0=0\)
only the pure seven is possible.

If \(Q>0,\ P_0=0\), the \(M=7\) check is the same
as at the connected corner. For \(M=6\) use costs
\(.4,.6,.8\) with subtractions
\(\{.1,.4\},\{.2,.3\},\{\sqrt2/10,2\sqrt2/5\}\).
Only gaps or negative values occur. In particular at
seven with cost .4 the values lie in \((.502,.506)\)
or \((.802,.806)\). With \(P_0>0\) also, the possible
pairs \((Q,P_0)\) are
\[
 \begin{array}{c|c}
 M=6 & (.4,\{.25,1/3,.5\}),\quad (.6,\{.25,1/3\})\\
 M=7 & (5/12,\{.25,1/3,.5\}),\quad (2/3,.25) .
 \end{array}
\]
By (90) the only values reaching .5 are at seven
with the smaller subtraction for the smallest chain
cost. These are in \((.58,.60)\) at \(P_0=.25\)
or \((.501,.505)\) at \(M=6,P_0=1/3\).
The others are negative or strictly between zero
and .5. Thus \(Q=0\), the second label is seven,
and \(P_0=0,.25\).

### Moving at seven

Although the exterior contacts can differ,
projection off the exterior and normalization gives
exactly the same wall \(yq-\sqrt{1+y^2}\,U\),
where \(U\) is the first unit dual of the detached
chain. At \(N=10\) the previous *A second motion
at seven* therefore applies with no change:
the next vertex, the height of \(n_4\) there
and its projection off the incident normals except
\(n_5\) are unchanged. This excludes the longer chain.

At \(N=9\) we have \(1.126<y<1.129\).
Use (86) with \(a=y\) in the notation of that equation.
The lower displacement ratio \(a/\sqrt{1+a^2}>.747\),
\(C>3.42,\ Z<2.76,\ e>.069\) give a difference
above .15 at the same \(\rho,\theta\).
Thus the four directions of the detached \(A_4\)
must tie. Outside we now have an inaccessible
dihedral of label seven and the same three possibilities
of rank at most three used in *The last tie*. Indeed
\(P_0=.25\) is possible only for a contact to one
of two singletons. The new weight at \(n_4\) still
exceeds one. The last-tie products apply verbatim
and \(1.126<a<1.129\) misses all three zero intervals.
This proves the assertion on the second weight.


## Two pure opposites on \(A_9+A_1\)

Here we exclude the detached pair with no contact
to the singleton from either of its walls.
By (90) both weights are now dotted. Use the entire
argument of *The detached pair with both weights
dotted in \(A_9\)*, allowing one further weight
\(\gamma_3\) at \(n_f\) in the third wall. We detail
all changes to that proof.

First \(q_0\) in (58) receives an additional
\(\gamma_3^2\). Projection off \(n_f\) together
with the retained chain gives exactly the same
formulas (58)–(63), with the actual products still
\(g\sqrt{1-q_0},m\sqrt{1-q_0}\).
The four-coordinate and moved comparisons remain valid
at all steps without this extra contact. In particular
an additional contact of the **fourth** wall would
just reduce \(a_0^2\) by at least .25 without changing
any product subtraction at the end of that proof.
We need only treat \(\gamma_3>0\).

The new corner cap throughout the first three
directions, including (61), is
\[
          C_3=\frac{7+5(1-e)}{7-5(1-e)} .
\]
Since \(H^2=(4/9)/(f-4/9)<1.66\), (75) gives
\(e>.03\). Retaining this in the initial
\(c_2+\beta n_2\) test gives
\[
      1-1/\beta^2\ge
               \frac{(.7+1.5e)^2}{6(1-e)},\qquad f>.717.
\]
As before \(g<.657,\ m^2+g^2<1\) and (61) holds.
The proof of the latter inequality uses (60)
and applies to every \(g\) in this interval.

If \(g>0\), then \(q_0=.25,\ g=1/\sqrt3\),
and \(m=0\) by the same (61) test at \(g=m=.5\).
Thus \(j=1,\ u>0\). For a double, \(L=\sqrt{8/9}\)
and \(t\le\sqrt{35/9}\), giving \(g<.5\)
even at \(S=2.72\) by (60). Higher weights fail
\(L<1\). For the simple,
\[
 L=2/3,\qquad
 t=S(\sqrt{15/16}\,L\sqrt{1+S^2}-g).
\]
Substitution on the right at \(S=2.50\) gives
a value of the product in (60) below .54,
so \(S>2.50,\ t>2.90\) by the same monotonicity.
This violates (61).

Now \(g=0\). If \(u=0\), then \(0<m<.79\)
as before, so \(q_0=.25,.5\) and
\(m=1/\sqrt3,1/\sqrt2\) respectively.
In the first case \(24f^2+57f-56=0\) by (62),
giving \(.9015<A<.905\) by (58).
In the second, \(.724<f<.725\) and
\(.77<A<.80\). These are gaps.

For \(u>0\) we have \(L\ge2/3\).
If \(L\ge\sqrt{2/3}\), the bounds at that
endpoint in the connected argument still give
\(m<.5\), since increasing \(L\) decreases \(T\)
and raises the lower bound on \(a\) in (62).
For \(L=2/3\) and \(j=1\), evaluation at \(t=3.4\)
gives \(a^2<.717\) and \(m<.56\). Thus again \(m=0\).

For \(L=2/3,\ j=2\), a possible \(m\ge1/\sqrt3\)
would require \(t>3.26\) by (62). Already
\(t\ge3.7\) violates (61) with \(e>.03\),
using \(H>1,\ S>1.57\). Up to 3.7, (62) gives
\(f>.80,\ S^2>4,\ H^2<1.25\), hence \(e>.045\)
by (75). But now
\[
      C^2>6+\tfrac32(3.26+1/\sqrt3)^2>C_3^2 ,
\]
again impossible.

The remaining case is \(m=0,\ j=1\). It has no
right contact since \(q_0<2/3\).
The old normals at (63) give exactly the same
identity for \(\zeta\) after clearing \(n_f\).
In particular
\[
           A=\frac{u+\sqrt{u^2+16(1-q_0)/7}}2 .
\]
With \(u=.5\), the three costs
\(.25,.5,\cos^2(\pi/5)\) give respectively
\((.950,.951),(.83,.85),(.75,.77)\).
The first interval is below \(\cos(\pi/10)\).
For the double, only \(q_0=.25\) is possible,
giving \(A>1.09\). Now
\(t^2=4.2(A+u/3)^2/(1-q_0)-1+L^2>35/9\),
impossible. Thus a detached pair on \(A_9+A_1\)
must use one singleton contact.


### A singleton contact on the first wall in \(A_9+A_1\)

In fact the detached **second** wall must be the
one using \(n_f\). Suppose the first wall uses it.
Retain \(H,S,\mu,\gamma\) from the finite-weight
argument, now with \(\beta>1\). Clear \(n_f\)
from the first and third walls together with the
usual right chain for the third, and keep the same
\(g,m\) on the normalized projections. They are
pairings of actual normals with positive combinations
of actual normals. The identities (58)–(63) still apply,
and the actual negative products are now
\[
       g\sqrt{1-q_0},\qquad
       \mu m\sqrt{1-q_0}-\gamma\gamma_3 .
                                                               \tag{91}
\]
The normalized first weight \(\alpha\) is greater
than one by deletion 2, so the first wall still
differs from the third.

For \(H^2<1.66\) the initial argument needs
only \(C<3.06\), the right angles, and the
\(c_2+\beta n_2\) test, which are unchanged.
From \(\gamma\le\mu H\sqrt{T(e)}\)
we have \(\gamma=.5\), since
\(\sqrt{1.66 T(.227)}<1\). Thus
\[
 e\ge J(1/\sqrt{3H^2})^2>.05 .
\]
The resulting bound \(f>.717\) from the previous
case sharpens this to \(e>.057\). Hence
\(C_3<5.13\) and \(f>.721\).

As before \(g<.657\) and (61) holds. If \(g>0\)
and \(\gamma_3=0\), the previous connected argument
applies since the lower gap on positive \(m\)
only grows. If \(g>0\) and \(\gamma_3>0\),
then \(q_0=.25,\ g=1/\sqrt3,\ m\ge1/3\)
by (91). In (61), use \(St>5.34\),
\(t+gS\ge2\sqrt{gSt}\) and
\(1+H^2+S^2\ge5\) to contradict \(C\le C_3\).
Thus \(g=0\).

First allow \(\gamma_3=0\).
The connected proof through (62) still gives exactly
the previous \(m=0\) cases. Its final wall comparison
for \(m=0\) uses only that \(n_2\) has just the contact
\(\beta\) on \(c_2\), and \(n_3\) has its contacts
on \(D,n_4\). Both assertions remain true, and any
cost on \(c_1,n_f\) is zero or at least .25.
This excludes \(m=0\). We now check positive \(m\).

For \(u=0\), the bound \(f>.721\) gives \(m<.74\).
Hence \(q_0=0,\ m=1/\sqrt3\), since at \(q_0=3/7\)
one would need \(m\ge\sqrt{7/12}\).
Now \(24f^2+57f-56=0\) as before, but this time
\[
      1.0415<A<1.042,\qquad 1.886<t<1.887 .
\]
Here the first shadow improves the mass to \(e>.063\).
The feasible \(A D+n_3\) would require
\[
 A t-\sqrt{A^2-1}
 \le\sqrt{(1-e)(2A^4+(A^2-.5)^2+.25)} ,
\]
where the left side exceeds 1.67 and the right
side is below 1.665.

For \(u>0\) the bounds at (62) still exclude
every positive \(m\) except at \(u=.5,\ q_0=0\),
since in that argument the exclusions used only
lower bounds on the positive product.
In this last case we need \(m\ge1/\sqrt3\).
At \(j=1\) substituting \(t=3.15\) in (62)
gives \(f<.721,\ m<.56\), impossible by monotonicity.
At \(j=2\) we need \(t>3.05\) by (62).
At \(t\ge3.4\), (61) violates
\(C<5.13\) already using \(1+H^2+S^2\ge5\).
For \(t\le3.4\), (62) gives \(f>.80\)
and \(H^2<1.25\). Thus \(e>.077,\ C_3<4.88\).
Again (61) gives \(C^2>5+\tfrac32(3.05+1/\sqrt3)^2\),
impossible.

Finally consider \(\gamma_3>0\). A positive second
product in (91) would give \(m\ge1\), so
\[
            m=\frac{\gamma_3}{\sqrt{3(1-q_0)}}>0 .
                                                               \tag{92}
\]
At \(u=0\), \(m<.74\) as before. With only
the singleton cost we may take \(\gamma_3=.5,1/\sqrt2\).
For the simple, \(m=1/3,\ .809<f<.813\)
and (58) gives \(.78<A<.808\).
For the double, \(m=1/\sqrt3\) gives the same
quadratic in \(f\) as before and \(.72<A<.75\).
Both are gaps. With a further right contact,
\(m<.74\) leaves only \(\gamma_3=.5,\ q_0=19/28\).
Then \(m^2=7/27\) gives exactly \(f=16/21\)
by (62). But \((\mu\alpha)^2=.75 f/(1.8(f-4/9))=1\)
is impossible for an actual weight.

For \(u>0\) the same tangent estimates as after
(90) exclude \(L\ge\sqrt{2/3}\) when
\(\gamma_3\ge1/\sqrt2\), since \(m\ge1/\sqrt3\).
With \(\gamma_3=.5\) and \(u=1/\sqrt2\), use
\(L=\sqrt{8/9}\) and \(T=\sqrt{35/9}\)
in (62). This gives \(m<0\) at \(j=1\)
and \(a>.939\) at \(j=2\).
Thus \(u=.5,\ L=2/3,\ m=1/3\).
At \(j=2\), substitution at \(t=2.86\) gives
\(a>.939,\ m>1/3\), again impossible.

At \(j=1\), (62) by its two endpoint values gives
\(3.064<t<3.078,\ .732<f<.734\). Then (61)
gives \(C>4.30\), so \(e<.14\) by the corner cap.
The singleton opposite is pure. Its product
\(s_f\mu H-\sqrt{1+s_f^2}/2\) with the first
wall is less than .5 by \(s_f^2\le H(.14)\)
and \(H^2<1.55\). It must therefore vanish.
But the product with \(c_2\) now has square
\[
        (s_f S)^2=\frac{S^2}{3H^2-1}
                 =\frac{f(f-4/9)}{(1-f)(16/9-f)} .
\]
For \(.732<f<.734\) this lies strictly between
.75 and .79. This last gap excludes the first
singleton contact.


### A singleton contact on the second wall in \(A_9+A_1\)

Now write
\[
 c_1=Hp-\alpha\omega_1,\qquad
 c_2=\mu(Sp-\beta'\omega_2)-\gamma n_f,\quad
 \mu=\sqrt{1-\gamma^2},\quad \beta=\mu\beta' .
\]
The weight \(\beta\) is at least a five by the native
norm and affine star tests. The only possibility with
\(\beta'\le1\) is a five and \(\gamma=.5\).

In this exceptional case use the earlier corner
containing \(n_2,c_2,c_1,n_f,4,\ldots,9\).
The dihedral is replaced by \(H_3=(n_2,c_2,n_f)\).
The same formulas at (90) hold for \(C,r_1,r_3,Z\)
with \(J_0=1/(4(1-(\beta')^2))\).
They give
\[
 1.963<J_0<1.964,\quad C>4.14,\quad Z<3.57,\quad
 1.179<r_3<1.181 .
\]
Thus (52) requires \(\tau<.8\). The part of
the product with \(n_3\) before subtracting outside
contacts is below .5. A contact to \(H_3\) is possible
only by a simple at \(n_f\), which would subtract
\(\beta/(8(.75-\beta^2))>1\) by the \(H_3\) inverse.
Consequently there is no such contact, and the
product must vanish.

Use (90), with \(P_0=\xi^2,\ \xi=-d\cdot c_1\).
Then
\[
 1.10<r_1y<1.12,\quad 1.33<\alpha<1.36,\quad
 .917<\Gamma<.920 .
\]
The old product \(r_1 y\sqrt{1-Q-\xi^2}-\alpha\xi\)
excludes \(\xi>0\): at \(.5,Q=0\) it lies in
\((.26,.32)\), and otherwise it is negative.
With \(\xi=0\), (90) at the four nonzero chain
costs gives negative values or gaps as in that
argument, and \(\Gamma\) itself is in a gap.
This excludes the \(H_3\) case.

Suppose henceforth \(\beta'>1\).
The \(c_2+\beta n_2+\gamma n_f\) test, divided
by \(\mu\), is just the earlier \(c_2+\beta n_2\)
test with \(\beta'\) in place of \(\beta\).
In particular \(S>1.57,\ H^2<1.66\), then
\(e>.03\) by (75) for \(c_1\). Again
\(f>.717,\ C_3<5.52\).
The same formulas with \(D\) the normalized
third wall projection give the products
\[
           \mu g\sqrt{1-q_0}-\gamma\gamma_3,\qquad
           m\sqrt{1-q_0} .                              \tag{93}
\]
Here the third wall differs from the second by the
negative squared norm on clearing \(n_2,n_f\).
As before \(g<.657,\ m^2+g^2<1\), and (61) holds.

#### Positive \(g\)

The gap in (93) and the allowed costs give just the
following possibilities.

* A positive first product requires \(\gamma=.5\),
  \(q_0=0,\ g=1/\sqrt3\).
* A shared singleton contact with zero first product
  allows \((\gamma,\gamma_3)=(.5,1/\sqrt2)\)
  or the reverse, each with no chain cost and
  \(g=1/\sqrt3\). Two simples give \(g=1/3\)
  without chain cost or \(g=\sqrt{7/27}\)
  with \(q_0=19/28\).
  In the latter case \(u=0,\ m>0\), so
  \(m^2\ge7/9\), impossible.

At \(g=1/\sqrt3\) one has \(m=0\) by (61) as
for \(g=.5\) in the connected proof. Thus \(j=1\)
and \(L\) is at least \(1/\sqrt3\). For \(L=2/3\)
the test in *Two pure opposites* applies unchanged.
For \(L=1/\sqrt3,\sqrt{2/3}\) use
\[
 t=S(\sqrt{15/16}\,L\sqrt{1+S^2}-1/\sqrt3).
\]
Substitution into (60) at \(S=2.63,2.25\),
respectively, gives product below .55. Thus \(S\)
exceeds the indicated value, and \(t>2.60,3.07\)
respectively. Both violate (61) with \(C<5.70\).
For \(L\ge 2\cos(\pi/5)/\sqrt3\) monotonicity of
\(KR+d_1L\) in \(L\) is unnecessary: use
\(t\le\sqrt{35(1-L^2)}\) in (60), at \(S=2.72\).
The resulting upper bound is decreasing in \(L\)
and is below .5.

This leaves \(g=1/3,\ \gamma=\gamma_3=.5,\ q_0=.25\).
Then \(m=0\) or \(m\ge1/\sqrt3\). In the positive
case, \(m\ge\sqrt{2/3}\) violates (61), since
\(St\ge(K+g)/(1-K)>4.6\) and \(1-m^2-g^2\le2/9\).
For \(m=1/\sqrt3\) and \(j=1,\ u>0\), (60) gives
\[
          t+S/3=mJ+\sqrt{15/16}\,SL\sqrt{1+S^2}>3.37,
\]
using \(S>1.57,\ J>2.60,\ L\ge2/3\). This again
violates (61). In all other cases \(t=J/\sqrt3-S/3\).
We must have \(S>2.11\). Indeed at 2.11 substituting
this \(t\) in (60) with \(L=0\) gives product below
.33. For \(j=2\), the spatial part \(KR+d_2L\)
is at least \(K\sqrt{1+t^2}\) as \(t>1.69\)
by \(St>4.6\). Thus the same bound applies by
monotonicity of \(J/\sqrt3-S/3\) and of the product
on its positive branch. Now \(H^2<1.20\), so
\(e>.047\) by the first wall. But (61) gives
\[
    C^2>2+2.11^2+\tfrac95(2.876+1/\sqrt3)^2>C_3^2 ,
\]
using \(J(2.11)/\sqrt3>2.876\), with \(J(S)\)
from (60).

For \(m=0\), \(j=1\) and \(L\ge2/3\).
At \(L=\sqrt{8/9}\), \(t\le\sqrt{35/9}\)
already makes the product below \(1/3\) at \(S=2.72\).
Thus \(L=2/3\) and
\(t=S(\sqrt{5/12}\sqrt{1+S^2}-1/3)\).
Substitution in (60) at \(2.24,2.26\) gives
\[
   2.24<S<2.26,\qquad 2.79<t<2.86 .
\]
The vertex of (61) has components \(c_1\),
the chain \(c_2,n_f,d\), with \(d\) the actual
third wall, and \(4,\ldots,9\). As in the positive
product case above, \(e>.047\).
Writing \(q=Cp-V,\ Z=V\cdot U_3\), we get
\[
 C>4.60,\qquad
 \frac ZC=
 \frac{t-\sqrt{27/20}\,L\sqrt P/\sqrt f}
      {R-\sqrt{27/20}\,L\sqrt P K}<.90,
 \qquad P=4/9 .
\]
Here the middle formula uses \(q\cdot c_1=q\cdot D=0\).
The old \(n_3\) has weight
\(A=\sqrt{.75}\,R/\sqrt{4.2}-1/6\) at \(d\), so
\(r_3^2=1.5A^2-4/7\). In particular \(1<r_3<1.09\).
Its projection off the incident normals except
\(n_4\) gives a feasible tangent
\(\sqrt{3/7}/r_3>.60\).
But (52) at .60 with the right side multiplied
by \(\sqrt{1-e}\) fails at \(C=4.60,\ Z=.90C,\ e=.047\),
and the squared difference increases with \(C\).
Thus \(g=0\).

#### Zero \(g\)

Now \(\gamma_3=0\), so the connected reduction
(62) through the table at (63) is unchanged.
Indeed it uses only the projected \(\beta'\) in
the formulas, and each four-coordinate exclusion
uses only the third wall and \(n_3\).
At \(m=0\) the formulas involving the \(r_i\)
are still valid: project \(c_2\) off \(n_f\) and
normalize in the tangent space at the new vertex.
As \(n_1,n_2,n_3\) miss \(n_f\), this gives the
same three norm and product identities.

For lines one and two of the table following (63),
\(.720<f<.725\). Then
\(\beta^2=\mu^2/(3.2(1-f))\) lies between
\(\cos^2(\pi/7)\) and \(\cos^2(\pi/8)\) if
\(\gamma=.5\), below the required five for larger
\(\gamma\). For the fourth line
\[
 \zeta=(1/\sqrt2+\sqrt{1/2+16/7})/2,\qquad
           (\beta')^2=1+1/(4u\zeta),\qquad u=1/\sqrt2 .
\]
At \(\gamma=.5\) this puts \(\beta^2\) in
\((.9731,.9734)\), between the squared cosines
for nineteen and twenty. At larger \(\gamma\)
it is below the five. For the third line, the
connected argument only uses the products with
\(n_1,n_3\), both orthogonal to \(c_2,n_f\).
Any cost on this pair is zero or at least .25
as required in that argument. Its last product
gap thus still applies. This finishes the proposed
exclusion of a detached first pair on \(A_9+A_1\).


## Height and product bounds for the detached \(A_8+A_1\) pair

Take \(N=9\). For a detached pair, denote the two
weights at \(n_f\) by \(\gamma_1,\gamma_2\), with
\(\gamma_1\gamma_2=0\), and put
\(\mu_i=\sqrt{1-\gamma_i^2}\). Thus
\[
 c_1=\mu_1(Hp-\alpha\omega_1)-\gamma_1n_f,\qquad
 c_2=\mu_2(Sp-\beta'\omega_2)-\gamma_2n_f .
\]
Use \(P=7/16,\ K=\sqrt{4/7},\ B=\sqrt{3/7}\).
We have \(f=S^2/(1+S^2)=1-9/(28(\beta')^2)\)
and \(H^2=P/(f-P)\).

Again \(\beta'>1\). Indeed (90) treats the case
\(\gamma_2=0\), and the only extra possibility
is the same \(H_3\) with \(\gamma_2=.5\),
\(\mu_2\beta'=\cos(\pi/5)\).
For this use the same (90) argument as for \(N=10\),
with \(M=6\). We have \(e>.05\) by the singleton
shadow, \(C>4.08,\ Z<3.48,\ r_3<1.176\), so (83)
forces \(\tau<.79\). The \(H_3\) contact is again
impossible and the \(n_3\) product vanishes.
The bounds on \((r_1y,\alpha,\Gamma)\) are now
\((1.09,1.11),(1.34,1.36),(.926,.929)\).
In the product with \(n_1\), \(\xi=.5,Q=0\)
gives \((.26,.30)\), while all other positive
\(\xi\) give negative products. At \(\xi=0\)
the values in (90) miss the spectrum just as before
using chain costs \(.4,.6,.8\).

### The cap for the third vertex

Since \(H^2<1.82\), (75) or the singleton shadow
gives \(e>.03\). After clearing \(n_f\), the
\(c_2+\mu_2\beta'n_2+\gamma_2 n_f\) comparison gives
\[
   1-\frac1{(\beta')^2}\ge\frac{(11/18+1.5e)^2}{6(1-e)} .
\]
Thus \(f>.7023,\ S>1.535,\ H^2<1.653\),
so \(\gamma_1\le.5\) by the shadow and
\(e>.035\) as above. Also \(1+H^2+S^2<3.04^2\)
gives \(S<2.70,\ f<.88,\ H>.99\).
Write \(C_3=(7-3e)/(1+3e)<6.25\).

Use (58) for the projection \(D=tp-RU_3-LW_j\)
of the third wall \(d\), with
\[
   q_0=k(6-k)\delta^2/3+\gamma_3^2,\quad
   L=\frac{2u}{\sqrt{3(1-q_0)}},\quad R=\sqrt{1+t^2-L^2},
   \quad A=\frac{\sqrt{1-q_0}}2 R-\frac{ju}3
                     -\frac{(6-k)\delta}6 .
\]
Here \(\delta\) is the possible contact at \(3+k\).
We have \(t^2\le(C_3^2-1)(1-L^2)\).
The projections of the first two have negative
products \(m,g\) with \(D\), respectively.
The actual products are
\[
     \mu_1 m\sqrt{1-q_0}-\gamma_1\gamma_3,\qquad
     \mu_2 g\sqrt{1-q_0}-\gamma_2\gamma_3.
\]
Both first walls differ from the third by their
normalized weights above one. As in (60), put
\[
 \begin{split}
 d_j&=jB/2,\qquad J=\sqrt{(1+S^2)(9S^2/7-1)},\\
 g&=St-\sqrt{1+S^2}(KR+d_j L),\\
 m&=\frac{t+gS-\mathbf 1_{j=1}(3B/2)\,S L\sqrt{1+S^2}}{J}.
 \end{split}                                                 \tag{94}
\]
The transverse coefficient
\(U_1\cdot W_1-\sqrt P\, U_2\cdot W_1=3\sqrt3/8\)
gives this last identity.

As in the proof of the polygon at (79), a product
\(g>1\) would give
\[
   C_3\ge (S+gt)/\sqrt{g^2-1},\quad
   1/S<g/S\le t-K\sqrt{1+t^2}/\sqrt f .
\]
In the last inequality we used spatial correlation
at least \(K\). Indeed for \(L>0\), even
\(t(\sqrt f-K)>d_jL\) gives \(t>1\), whence
\(KL/(R+\sqrt{1+t^2})<d_j\).
Use the following upper bounds \(S_*,C_*,a\)
for \(S,C_3,g/S\), respectively.
The second line uses \(H^2<1.02\) and thus
\(e>.054\) once \(S>2.55\).

| \(S_*\) | \(C_*\) | \(a\) | test \(t_0\) |
|---|---|---|---|
| 2.55 | 6.25 | \(.189t-.064\) | 3.9 |
| 2.70 | 5.90 | \(.194t-.067\) | 3.6 |

Both rows give
\((1+ta)^2-C_*^2(a^2-1/S_*^2)>0\).
Indeed \(t>2.2\), and up to 2.6 direct substitution
of the lower endpoint in the first term, upper in
the second, suffices. Beyond 2.6 the polynomial
is convex with value above 1.4 and derivative
in \((0,.4)\) at \(t_0\).
This proves \(g<1\). Now (16) gives \(g<.69\).
The same argument as at (61) gives \(m^2+g^2<1\):
if it were greater, (94) gives a feasible cosine
at least \(2\sqrt{J(H+J)}>6.25\).
Use \(J>2.60,\ H>1.24\) up to \(S=1.6\),
then \(J>2.85,\ H>.99\).

Thus the vertex \(q=Cp-V\) on these three walls
and the retained old normals satisfies (61), with
the sharper bound
\[
        C^2=1+H^2+S^2+
             (t+mH+gS)^2/(1-m^2-g^2),\qquad C<5.62 .       \tag{95}
\]
For the bound write \(T_1=\sqrt P/\sqrt f\),
\(Z=V\cdot U_3\). Since \(V\cdot U_1=CT_1\),
\[
 Z/C\le T_1/2+\sqrt{.75}\sqrt{1-C_3^{-2}-T_1^2},\qquad
 2(C-1)^2\le(1-e)(C^2-1+Z^2/2).
\]
Split \(T_1\) at \(.705,.72,.735,.75,.765,.78,.79\).
From the left endpoints get upper bounds
\(.951,.945,.939,.931,.923,.915\) on \(Z/C\).
From the right endpoints and (75) or the shadow
use lower bounds \(.052,.048,.044,.040,.037,.035\)
on \(e\), using \(H^2=T_1^2/(1-T_1^2)\).
The right side of the second inequality is at
most \(1.379 C^2-.948\) in every interval.
This gives (95).


### Excluding a positive projected second product

Suppose \(g>0\). If its actual product is positive,
using \(g<.69\) gives \(g=.5,1/\sqrt3,\sqrt{3/7}\)
according as the single nonunit factor in the product
has squared length \(1,.75,7/12\), the first case
meaning no cost. For zero actual product with shared
singleton the possible values are \(g=1/\sqrt3\)
with \(\{\gamma_2,\gamma_3\}=\{.5,1/\sqrt2\}\),
or \(g=1/3,.5\) with two simples. At the shared
\(g=.5\) there is a further simple chain contact,
\(q_0=2/3\). This implies \(u=0\), hence
\(m>0,\ m^2\ge.75\), impossible.

For \(g\ge.5\) we must have \(m=0\). Indeed
\[
 St\ge (K+g)/(1-K),\qquad
             t+gS\ge2\sqrt{gSt}.
\]
At \(m,g\ge.5\) this contradicts (95), using
\(1+H^2+S^2\ge (1+\sqrt P)/(1-\sqrt P)>4.90\).
If \(0<m<.5\), the only possibility here is a
shared singleton on the first and third with
\(\gamma_1=\gamma_3=.5,\ m=1/3,\ g=1/\sqrt3\),
also violating (95).

Consequently \(j=1,\ u>0\). We have
\(t=S((3B/2)L\sqrt{1+S^2}-g)\).
For \(L\ge2\cos(\pi/5)/\sqrt3\), already
the upper test \(S=2.70,\ t=\sqrt{38.0625(1-L^2)}\)
in (94) gives \(g<1/3\). The remaining endpoint
checks are below. At each listed lower \(S\),
substituting the displayed \(t\) in (94) gives
a product less than the required \(g\). Thus both
lower bounds follow by monotonicity on the positive
branch. All but the first row violate (95), using
\(C^2>1.98+S^2+(t+gS)^2/(1-g^2)\).

| \(g\) | \(L\) | lower \(S\) | lower \(t\) |
|---|---|---|---|
| .5 | \(1/\sqrt3\) | 2.52 | 2.61 |
| .5 | \(\sqrt{2/3}\) | 2.22 | 3.22 |
| \(\sqrt{3/7}\) | \(\sqrt{4/7}\) | 2.25 | 2.62 |
| \(1/\sqrt3\) | \(1/\sqrt3\) | 2.58 | 2.55 |
| \(1/\sqrt3\) | \(2/3\) | 2.44 | 2.79 |
| \(1/\sqrt3\) | \(\sqrt{2/3}\) | 2.23 | 3.07 |

In the first row substitution at 2.56 gives the
reverse inequality, so \(t<2.72\). Here \(e>.054\)
by (75) or the shadow. From \(q\cdot D=0\), at \(j=1\)
we have
\[
          Z/C=\frac{t-2L T_1/\sqrt3}{R-L/\sqrt3}.         \tag{96}
\]
Using \(T_1>.705\), this gives \(Z/C<.90\),
contradicting the uncentering inequality in (95)
since \(C>5.31\).

### Two simple contacts to the singleton

It remains to check \(g=1/3,\ \gamma_2=\gamma_3=.5\),
with \(q_0=.25\). Here \(m=0\) or \(m\ge1/\sqrt3\).
As in the analogous case at (93), \(m\ge\sqrt{2/3}\)
already violates (95) by \(St>4.46\).
For \(m=1/\sqrt3\) and \(j=1,\ u>0\),
(94) gives \(t+S/3>3.33\) by \(J>2.60,\ S>1.535\),
again violating (95).

Suppose \(m=1/\sqrt3\) and \(t=J/\sqrt3-S/3\).
At \(j=2,\ u>0\) substitution at \(S=2.20,\ L=2/3\)
gives product below \(1/3\), also an upper test
there for larger \(L\) since \(d_2=B\) and \(t>1.65\).
Hence \(S>2.20,\ J/\sqrt3>3.18\), contradicting
(95) by \(C^2>1.98+2.20^2+\tfrac95(3.18+.99/\sqrt3)^2\).

At \(u=0\), (94) tested at \(2.076,2.082\)
gives
\[
 2.076<S<2.082,\quad 2.14<t<2.16,\quad
 C>5.28,\quad Z/C=t/R<.908 .
\]
Here \(H^2<1.177\), so \(e>.048\) by (75).
The exterior consists of the chain \(c_1,d,n_f,c_2\),
since \(d\) meets \(c_1\) in a simple bond by the
actual first product. At \(q\) we have
\[
       A=\sqrt{.75}\,R/2,\qquad r_3^2=2.4 A^2-7/12 .
\]
Thus \(n_3\) projected off the incident normals
except \(n_4\) forces a displacement of at least
\(\sqrt{5/12}/r_3>.459\).
This fails (83) already at \(C=5.28,\ Z=.908 C\).

Finally suppose \(m=0\). Then \(j=1,\ L=2/3\),
since the higher \(L\) failed the upper test even
at product \(1/3\). Substituting
\(t=S(B\sqrt{1+S^2}-1/3)\) in (94) at \(2.206,2.214\)
gives
\[
   2.206<S<2.214,\qquad 2.762<t<2.784,\qquad
   C>4.54,\quad Z/C<.90
\]
by (95),(96). Also \(e>.05\) by (75).
Thus (83) requires \(\tau<.72\) on the first
axis of the detached chain.
Now \(c_1\) is a singleton and \(c_2,n_f,d\)
form \(A_3\). At this vertex
\[
 \begin{split}
 \beta^2&=.75(1+S^2)/(28/9),& r_2^2&=1.5\beta^2-1,\\
 A&=\sqrt{.75}\,R/2-1/6,& r_3^2&=1.5A^2-7/12 .
 \end{split}
\]
Thus \(1.072<A<1.082,\ 1.12<r_2^2<1.1343\).
The new opposite on this axis differs from \(n_2,n_3\)
by the dotted contacts \(\beta,A\). The uncorrected
product with \(n_3\) is at most
\((.72r_3-\sqrt{5/12})/\sqrt{1-.72^2}<.22\).
Any contact to \(A_3\) subtracts at least \(A/4\).
Hence there is none and the product vanishes.

Set \(y^2=(5/12)/(r_3^2-5/12)\).
Then \(.78<r_2y<.809\).
The product with \(n_2\) must be \(r_2 y\sqrt E\)
where \(E\) is one minus the cost on \(c_1\)
and on \(5,\ldots,8\). The possibilities
\(E=1,.75,.6,.5\) or \(E\le.35\) all give gaps.
Only \(E=.4\) remains, requiring a simple inner
contact on the retained \(A_4\). Then the weight
on \(n_4\) is \(\sqrt{.24(1+y^2)}\) minus .2 or .3,
strictly between zero and .5.
This excludes every positive \(g\).


### Zero second product on the shorter chain

We now have \(\gamma_2\gamma_3=0\) and
\[
 a=\sqrt f=K\sqrt{1+(1-L^2)/t^2}+d_j L/t,\qquad
 m=\frac{\sqrt P(1-f)t-\mathbf1_{j=1}(3\sqrt3/8)a L}
                {\sqrt{f-P}} .                              \tag{97}
\]
As in (62), \(a\) decreases and \(m\) increases
on its nonnegative branch.
For \(u'=u/\sqrt{1-q_0}\),
\[
      Z/C=\frac{t-u'\sqrt{D_j}\,T_j}{R-2ju'/3},\qquad
              T_1=\sqrt P/a,\quad T_2=a .
                                                               \tag{98}
\]
For \(u=0\) take \(Z/C=t/R\).
If \(\gamma_1=.5\), then \(e>.055\) by the shadow
with \(H^2<1.653\), hence \(f>.7055\).

First take \(u=0\). The exact equation is
\[
     m^2=\frac{(1-f)^2}{4(f-7/16)(f-4/7)} .
\]
It gives \(0<m<.800\), and \(m<.78\) for \(\gamma_1=.5\).
For a positive actual first product we need
\(\gamma_1\gamma_3=0\), since otherwise \(m\ge1\).
For zero actual product we need \(\gamma_1=.5\)
and (92). Using the possible costs
\(q_0\) leaves the following checks. When a correction
is present the two possibilities correspond to the
two end positions of the chain.

| \(\gamma_1\) | \(q_0\) | \(m\) | \(f\) | \(A\) |
|---|---|---|---|---|
| 0 | 0 | .5 | \(28/37\) | \(\sqrt{49/48}\) |
| 0 | 0 | \(1/\sqrt2\) | \((.716,.7162)\) | \(>1\) |
| 0 | .25 | \(1/\sqrt3\) | \((.7396,.7397)\) | \((.90,.91)\) with \(A>.905\) |
| 0 | \(5/12\) | \(\sqrt{3/7}\) | \((.724,.726)\) | \((.40,.43),(.73,.76)\) |
| 0 | .5 | \(1/\sqrt2\) | \((.716,.7162)\) | \((.78,.80)\) |
| .5 | 0 | \(1/\sqrt3\) | \((.7396,.7397)\) | \((1.048,1.049)\) |
| .5 | \(5/12\) | \(2/\sqrt7\) | \((.708,.710)\) | \((.44,.46),(.78,.79)\) |
| .5 | .25 | \(1/3\) | \((.804,.806)\) | \((.80,.808)\) |
| .5 | .5 | \(1/\sqrt3\) | \((.7396,.7397)\) | \((.73,.75)\) |
| .5 | \(2/3\) | .5 | \(28/37\) | |

The last row would give \((\mu_1\alpha)^2=1\).
In the first row \(D\) is the actual wall and
\(D+A n_3\) requires
\[
 \sqrt{4A^2-1}-\sqrt{2.5(1-e)}A\le\sqrt{A^2-1},
\]
which fails for \(e>.035\).

In the sixth row \(f=(-55+\sqrt{9297})/56\).
If \(e<.14\), the pure singleton opposite must be
orthogonal to \(c_1\). Indeed
\(s_f\mu_1H-\sqrt{1+s_f^2}/2<.5\)
by \(s_f^2\le H(.14)\).
But \(s_f S=\sqrt{S^2/(3H^2-1)}\)
lies in \((.91,.9238)\). If \(e\ge.14\)
the comparison on \(A D+n_3\) fails instead:
\[
 A\sqrt{4A^2-1}-\sqrt{A^2-1}
   \le \sqrt{.86(2A^4+(A^2-.5)^2+.25)} .
\]
Indeed the left side exceeds 1.616 and the right
is below 1.615, using
\(1.04839<A<1.04845\) from the exact \(f\).
All other displayed nonempty \(A\) intervals except
row two are gaps. Keep that second row.

### Positive left weight on the third wall

Take \(u>0\). First, \(L\ge 2\cos(\pi/5)/\sqrt3\)
gives \(m<0\) at \(j=1\) or \(a>.939\)
at \(j=2\), by (97) at \(t\le2.202\).
If \(m\ge1/\sqrt2\), then \(t>3\) by (97) at 3,
even at \(L=1/\sqrt3\), since increasing \(L\)
there increases \(a\) and decreases \(m\).
But (95) then gives
\(C^2>4.90+2(3+.99/\sqrt2)^2\), impossible.

At \(q_0=5/12\) we have \(u=.5,\ L=\sqrt{4/7}\).
The first product gap and \(m<1/\sqrt2\) leave
\(m=0,\sqrt{3/7}\). At \(j=1\), substituting
\(t=3.6\) gives \(f<.7023,\ m<.62\), hence only
zero is possible. At \(j=2\) a positive value
needs \(t>3.34\) by (97), violating (95) since
\(C^2>4.90+\tfrac74(3.34+.99\sqrt{3/7})^2\).

The remaining \(L\) can be \(1/\sqrt3,2/3,\sqrt{2/3}\).
For positive actual first product, the only surviving
values of \(m\) are \(.5,1/\sqrt3\). For zero actual
first product with \(m>0\), (92) gives \(1/3,1/\sqrt3\).
The following tests use
\[
  2(C-1)^2\le (1-e)((1+(Z/C)^2/2) C^2-1).                 \tag{99}
\]
For \(L=\sqrt{2/3}\), \(t\le\sqrt{38.0625/3}\).
At this endpoint \(m<.48\) for \(j=1\).
At \(j=2\), \(m\ge.5\) requires \(t>3.36\)
and \(m=.5\) also requires \(t<3.42\) by (97).
Hence \(f>.839,\ Z/C<.91,\ e>.051\)
by (97),(98) and the mass bound. For \(m=.5\)
use also \(f>.85\) by the upper bound on \(t\).
Then (95) gives \(C>5.23\) at .5 and \(C>5.45\)
at \(1/\sqrt3\), both violating (99).

For \(m=1/\sqrt3\) at the other two values of \(L\),
the intervals and bounds in the next table suffice.
They follow by the two endpoint values of (97),
then (98),(95), and the shadow or (75).
At \(L=1/\sqrt3\) one has \(\gamma_1=.5\).
For the bounds on \(Z/C\) use the upper endpoint
of \(t\) with \(T_j\) replaced by its lower bound.
In every row the given endpoints violate (99),
whose squared difference increases in \(C\) there.

| \(L\) | \(j\) | \(t\) | lower \(C\) | upper \(Z/C\) | lower \(e\) |
|---|---|---|---|---|---|
| \(2/3\) | 1 | \((3.35,3.40)\) | 5.46 | .904 | .035 |
| \(2/3\) | 2 | \((3.20,3.25)\) | 5.29 | .907 | .05 |
| \(1/\sqrt3\) | 1 | \((3.15,3.18)\) | 5.23 | .902 | .055 |
| \(1/\sqrt3\) | 2 | \((3.02,3.07)\) | 5.07 | .906 | .083 |

At \(m=1/3\), \(L=2/3,\ \gamma_1=\gamma_3=.5\).
For \(j=2\), evaluation at 2.85 gives \(t<2.85\)
and \(f>.872\). Then
\((\mu_1\alpha)^2=.75 f/((16/9)(f-7/16))\)
lies in \((.83,.85)\), a gap in the squared weights.
For \(j=1\), (97) gives \(3<t<3.02\),
\(.723<f<.726\). Thus \(C>4.22,\ Z/C<.892\)
and (99) requires \(e<.14\).
Again \(c_f\) is pure and its product with \(c_1\)
is less than .5, hence zero. Consequently
\[
          (s_f S)^2=\frac{f(f-P)}{(1-f)(4P-f)}
                                      \in(.71,.75),
\]
impossible.

At \(m=0\) the old corner identities preceding (63)
give \(j=1\) and
\[
  \zeta=\frac{u'+\sqrt{(u')^2+7/3}}2,\qquad
  A=\sqrt{1-q_0}\,\zeta-(6-k)\delta/6,\qquad
  r_3^2=u'\zeta,\quad r_2^2=1/(4r_3^2) .
\]
Indeed one may first normalize all three wall
projections off \(n_f,4,\ldots,8\), which gives the
same orthogonal decomposition. When \(u=.5\)
and \(q_0=.25,5/12,.5\), respectively, one gets
\(.957<A<.958\), a value in \((.46,.48)\) or
\((.79,.805)\), and a value in \((.83,.86)\).
These are all forbidden.

For \(u=.5,\ q_0=0\), \(1.0536<A<1.0537\).
Here \(r_2^2=(\beta')^2-1\) gives \(f>.78\)
and hence \(e>.044\). The comparison on \(A D+n_3\)
would require
\[
 A\sqrt{4(A+1/6)^2-2/3}-\sqrt{A^2-1}
 \le\sqrt{.956((A^2+A/2)^2+A^4+(A^2-.5)^2+.25)}.
\]
The left side exceeds 2.087 and the right side is
below 2.084. Thus only the double at zero cost
remains for \(m=0\).


### The fourth wall in the four remaining rows

All remaining cases have \(q_0=0\). Thus
\(4,\ldots,8\) is detached at \(q\). The following
bounds are from (95),(97),(98) and (83). For the
middle two rows substitute the indicated endpoints
in (97), and in the last use
\(A=\zeta,\ r_2^2=(\beta')^2-1\) from the preceding
old-wall identities.

| \(u,j\) | \(m\) | \(t\) | \(f\) | lower \(C\) | upper \(Z/C\) | lower \(e\) | upper \(\tau\) |
|---|---|---|---|---|---|---|---|
| \(0,-\) | \(1/\sqrt2\) | \((1.98,2)\) | \((.716,.7162)\) | 4.63 | .90 | .035 | .80 |
| \(.5,1\) | .5 | \((3.04,3.06)\) | \((.712,.715)\) | 4.78 | .90 | .035 | .80 |
| \(.5,2\) | .5 | \((2.91,2.93)\) | \((.834,.838)\) | 4.77 | .90 | .05 | .75 |
| \(1/\sqrt2,1\) | 0 | \((2.80,2.81)\) | \((.751,.753)\) | 3.64 | .874 | .04 | .88 |

The first two rows do not allow \(\gamma_2>0\),
since the squared native weight
\(\mu_2^2/((28/9)(1-f))\) lies in \((.82,.85)\)
at \(\gamma_2=.5\) and below the required five
at larger \(\gamma_2\). Likewise in the last row
use \((\beta')^2=1+1/(4u\zeta)\).
At \(\gamma_2=.5\) the squared native weight
lies in \((.971,.9725)\), between the values
at eighteen and nineteen. At larger \(\gamma_2\)
it is below the five.

Write \(d'\) for the new opposite, with tangent
\(\tau\) as bounded in the table. Its height is
\(a_0 y\) with \(y=\tau/\sqrt{1-\tau^2}\) and
\(a_0^2\) equal to one minus the cost on all
retained walls. Thus \(a_0=1\) or
\(0<a_0\le\sqrt{.75}\). In the first two rows,
\(n_2\) has just one contact, of weight
\(\beta'>1\) to the singleton \(c_2\).
Here \(r_2^2=(\beta')^2-1<.37^2\).
Since \(0<r_2a_0 y<.37(4/3)<.5\),
the product \(r_2a_0 y-\beta'(-d'\cdot c_2)\)
can be neither zero nor positive in the spectrum.

In the last two rows \(A>1\). We have
\[
    r_3^2=A^2/(1-m^2)-7/12,\qquad
    -d'\cdot n_3=
      a_0\frac{r_3\tau-\sqrt{5/12}}{\sqrt{1-\tau^2}}
      -\frac{A(\xi_3+m\xi_1)}{1-m^2},
\]
with \(\xi_1,\xi_3\) the respective contacts
to \(c_1,d\). At a positive \(m\) both these
walls miss the singleton, and at zero \(m\)
only \(d\) enters this formula. The two upper
bounds \(r_3<1.14,.921\) give an uncorrected product
below .36. Any nonzero subtraction would exceed .38.
Thus \(\xi_3=m\xi_1=0\) and
\(y^2=(5/12)/(r_3^2-5/12)\).

In row three use
\(r_1r_3=m\alpha A/(1-m^2)\).
Here \(1.177<A<1.189,\ 1.08<\alpha<1.09\),
giving \(.51<r_1 y<.55\).
The product \(r_1 a_0 y\) with the old \(n_1\)
therefore misses the spectrum, and the two walls
are distinct since \(\alpha>1\).
In row four \(r_2=1/(2r_3)\), so
\(.53<r_2y<.55\). The product with the old \(n_2\)
is \(r_2a_0 y-\beta'(-d'\cdot c_2)\).
Any positive contact to \(c_2\) gives a negative
value, and otherwise the product lies in a gap.

This finishes the proposed exclusion of a detached
first pair on \(A_8+A_1\) as well. In each singleton
extension at least one of the two first opposites
must have a contact to the retained chain.

