# Comparing the alternatives for an edge

These are local inequalities for the [same energy calculation](linear_program.md).
They use the original functional at every vertex. They require no bound
on the number of facets. The statements about a projected chamber apply
only to the indicated Coxeter face. The arguments and code need independent
source review.

## Retaining a common bound

Use the [complete disjunction](turn_projection.md) at a known vertex.
Write \(e\) for the tested upper limit on the squared length of the
tangent vector \(x\). Its old normal coordinates are \(\xi=N^\top x\),
with \(G=N^\top N\). For every surviving interval \(j\), the
[price test](price.hpp) gives coordinate enclosures and may give a
cap \(a_j^\top\xi\ge h_j>0\), with \(a_j^\top G a_j=1\).
Use the coordinatewise hull of the enclosures. For any proposed \(v\)
write \(u_j=v^\top G a_j\). If every cap exists and each \(u_j\ge0\),
then
\[
  v^\top\xi\ge\min_j
  \left(h_ju_j-\sqrt{(v^\top Gv-u_j^2)(e-h_j^2)}\right).
\]
Indeed, in alternative \(j\), split \(x\) and \(Nv\) into their
components along \(Na_j\) and perpendicular to it. The product of
the parallel components is at least \(h_ju_j\), while Cauchy gives
the stated bound on the transverse loss. The minimum covers the
union, even if an interval still contains impossible values.

If an interval is excluded by the energy price in the full parent,
discard it. Only a single remaining interval permits copying its
private rows to the parent. [The implementation](direction_support.hpp)
tries the cap axes and their sum, and omits a proposed cut if its
signs are inconclusive. The choices of vertex and direction order
tests. They do not constrain the domain.

## An unassigned opposite at a different vertex

For an old direction whose opposite has not been chosen, at least
one member of its current complete list is the true opposite.
Carry each candidate into a known adjacent vertex \(q\), using
the same coefficients against all the retained normals and the
contact equation against the incoming wall. It must differ from that
wall, since the old direction was still unassigned. For every axis
at \(q\), let \(A\) and \(s\) be the candidate's scaled slope and time.
If \(A>s\), it closes that axis at tangent \(s/A\). If \(0<A<s\),
it gives a tangent lower bound \(A/s\) by the
[shadow comparison](endpoints.md). A strictly earlier closing than
a certified opposite is impossible. The projected square can also
decide the sign, as in [the step calculation](projections.md#computing-a-step-from-its-projected-square).

Use the least lower bound and greatest upper bound over candidates,
with the whole interval \([0,1]\) when needed. If every candidate
closes one of a given pair of axes and misses the other, the actual
opposites on those axes must differ. The choice of which axis is
closed can depend on the candidate. Only this common conclusion
enters the [comparison](pending_steps.hpp). Combine the resulting
necessary bounds for different old directions by intersection.

## Continuing a trial before taking the union

Fix **one** surviving interval for an unknown wall on the \(i\)-th
edge at \(q\). Express its normal in the original coordinates by
[transport](continuation_lp.hpp), and adjoin it to the common Gram
array. Its contacts with every recorded wall obey the original
spectrum. Compute the vertex obtained by exchanging the \(i\)-th
normal for this one. The trial is conditional on the actual wall
being in the chosen interval. A change of basis with undecided
pivots can simply be skipped.

Starting at the new end, the [vertex comparisons](known_frontier.md)
now apply to this enlarged list. At any resulting vertex, when no
known wall can close an axis, the [same complete disjunction](turn_projection.md)
holds for the next opposite. This includes the contact against the
adjoined wall. If no alternative survives, discard the original
trial. Otherwise any common row from this calculation belongs
only to the trial. The [implementation](joint_returns.hpp) may
stop these additional comparisons at any point. Each unfinished
test retains all alternatives it has not excluded.

## Recovering the original heights in the five-dimensional face

Remove the specified \(D_4\) through the original maximum in dimension
nine. Use the notation of the [one-wall comparison](second_contacts.md#the-height-cap-on-a-section).
For a possible attachment \(a\), put \(c_a\) for its vector of contacts
on the removed set, \(D\) for the inverse Gram there,
\(B_{ab}=c_a^\top D c_b\), and \(\sigma_a=\sqrt{1-B_{aa}}\).
Let \(X,Y\) be unit heights on the section with attachments \(a,b\).
For unit ambient heights \(x_0,y_0\) and removed heights \(\eta\),
\[
  \sigma_a X=x_0+c_a^\top D\eta,\qquad
  \sigma_b Y=y_0+c_b^\top D\eta .
\]
If the negative product of the unit projected normals is \(g'\),
the ambient negative product is \(g=\sigma_a\sigma_b g'-B_{ab}\).
Keep every possibility in the ambient spectrum. The new wall must
have one attachment compatible with each recorded normal, including
exterior normals. Dropping correlations between old attachments only
enlarges this set.

For \(p,q\ge0\), let \(u=p/\sigma_a\) and \(v=q/\sigma_b\). A verified
upper bound \(L\) on \(u x_0+v y_0\) and an upper bound \(R\) on
\(\sqrt{\eta^\top D\eta}\) give
\[
      pX+qY\le L+R\sqrt{u^2B_{aa}+2uvB_{ab}+v^2B_{bb}}.
\]
This follows by Cauchy for \(D\). One can always use
\(L=(u+v)21/50\) from the [marked comparison](../compact_height_certificates.md#dimension-nine).
The existing [ambient pair bounds](wall.hpp) can decrease it for a
given \(g\). Take the maximum over the allowed pairs of attachments
separately for each objective. The [restoration test](restored_turns.hpp)
uses \((p,q)=(1,0),(0,1),(1,1)\). A separate Cauchy bound on a
spherical pair in the section may use \(\sqrt e\), since at every
vertex or projected point \(Y\) the squared spatial norm of the
same functional is \(F(Y)^2+E_{\rm section}-1\le E_{\rm section}\).

The [control](../../../results/compact_cwgale11_20261225.json)
uses both measured maxima of Bugaenko's eight-dimensional example.
At each it checks 328 original directed edges, including 320 for
which the additional change of vertex was used, and 45 comparisons
on the measured section. The cap and removed energy in that test
come from the example itself.

## Removing a parallel contact before taking intervals

In the same \(D_4\) projection, a perpendicular side has class
zero. Every other side joins a leaf of \(D_4\) by one simple
bond, so it has class \(1,2\) or \(3\), according to the leaf.
Its scale is \(1/\sqrt2\). The diagonal and off-diagonal
corrections between positive classes are \(1/2\) and \(1/4\).

For two different projected sides let \(g'\) denote their negative
unit product and \(g\) the negative product in the ambient chamber.
The list below follows by substituting the corrections above.
All the inequalities allow larger products, subject also to the
ordinary spectra.

| Classes | Relation | Possible \(g'<1\) | Necessary lower bound if \(g'>1\) |
|---|---|---|---|
| Both zero | \(g'=g\) | Ordinary finite labels | \(1\) |
| Precisely one zero | \(g'=\sqrt2\,g\) | \(0,1/\sqrt2\) | \(\sqrt2\cos(\pi/5)\) |
| Same positive class | \(g'=1+2g\) | None | \(2\) |
| Different positive classes | \(g'=1/2+2g\) | \(1/2\) | \(3/2\) |

In the second row a label four upstairs gives exactly \(g'=1\).
In the third row orthogonality upstairs gives the same value. At
this value the sum of the two projected normals is a future null
vector. Its products with these two normals vanish and with all
others are nonpositive by acuteness. Compactness forbids this
ideal point. These two preimages may therefore be omitted even
when an interval for a finite contact has upper endpoint one.
For the remaining contacts the [test](fork_contact.hpp) works
on closed intervals using the actual scales of both walls.
The [control](../../../results/compact_cwgale12_20261225.json)
checks 15 observed pairs at each maximum. The algebraic check
tries each ordered pair of the four classes and every ambient
label from two through ten. Nine preimages give the null case
and the other 135 are retained.

## Choosing a further direction

The [additional comparisons](additional_exits.hpp) choose an
adjacent vertex and then a still unfilled direction. The tests for
the two endpoints and for any new wall use the same variables as
at the original maximum. If the interval of lengths is too wide,
the next comparison can be tried after subdivision. Each child
retains the parent constraints and both closed children must be
excluded to discard an interval. A saved direction changes only
the order of these tests. Its full contact data are reconstructed
from the current set of walls.

## Using more than one exchange

A vertex with several known replacements can be used directly.
Choose \(n\) of the recorded walls with positive definite Gram.
They have a common point of the chamber by projection of the
interior centre onto their orthogonal complement. Indeed, the
projected vector is a sum of the centre and a nonnegative
combination of the chosen normals, by inverse positivity. The
projection is future timelike and satisfies all original walls by
acuteness. Normalization gives the vertex. This argument needs
neither a particular path to the vertex nor extremality there.

The [simultaneous test](corner_exits.hpp) applies the complete
disjunction at such a vertex and checks the proposed wall in the
other recorded frames. An unexamined frame supplies no obstruction.
Small widths, a trial linear objective and earlier successful
directions only select comparisons. A tentative edge length is
handled in its own subproblem. If a further move from its far end
does not exclude the whole interval, the original comparison
continues with that interval or its two children.

At each measured maximum of the eight-dimensional example the
[control](../../../results/compact_cwgale13_20261225.json) omits
each of three known walls in turn. It checks that the true
heights survive all returned inequalities and the price test. The
three sets gave 27 complete disjunctions at each maximum.

## Keeping the contact cosine unscaled

At a trial endpoint write \(A=F(a)\), \(W=zF(w)\) for an incident
unit wall \(a\) retained from the previous vertex and the trial
unit wall \(w\). The disjunction fixes a finite contact
\(-a\cdot w=c\), possibly enclosed by an interval for an unbounded
family of labels. Recovering this cosine by dividing enclosures of
\(zc\) and \(z\) discards useful information. Its lower bound \(l\)
is already known from the label.

Let \(B\) bound the norm of the projection of the functional onto
the span of the pair. In dimension nine the [Coxeter ridge
bound](diameter_walls.md) gives \(B^2=1-B_7\) for a multiple bond.
For a [simple bond](simple_pair.md) one can use \(B^2=49/80\).
On the marked five-dimensional section the general bound is
\(B^2=e\), the sectional energy threshold. A finite contact of
label at least five on that section must have **two** class-zero
lifts by the table above. Both unit walls are unchanged in the
ambient chamber and we may apply \(B^2=1/5\) there.

Write \(h=\sup z\), \(r=B\sqrt{1-l^2}\). Since \(W\) and \(A\)
are nonnegative, Cauchy on \(a,u=w+la,v=a+lw\) and \(w+a\) gives
\[
 \begin{aligned}
 A&\le r,\\
 W+hl A&\le hr, & lW+hA&\le hr,\\
 W+hA&\le hB\sqrt{2-2l}.
 \end{aligned}
\]
In the first row use \(F(v)\ge A\) and \(|v|^2\le1-l^2\).
In the other rows multiply the unscaled inequalities by \(h\)
and use \(hF(w)\ge W\). All of these tests continue to hold for
arbitrarily small positive values of \(z\).

There is a second comparison at the far end. Let \(T\) be its
unit tangent along the same edge, oriented away from the previous
vertex. In the previous frame put \(Y=tH-X_i=zF(T)\) for
\(t=\tanh L,\ z=\operatorname{sech}L\). Let \(k\) be the squared
length of the projection of \(w\) perpendicular to the retained
normals. Then \(T\) is orthogonal to \(a\) and \(T\cdot w=\sqrt k\).
The squared length of the projection of \(T\) to the pair is
\(k/(1-c^2)\). A lower bound on this number gives the
[reverse tangent estimate](steps.hpp) by resolving \(T\) into its
two projections and using the unit bound on the entire tangent
functional at the endpoint.

When \(a,w\) form an isolated component there, \(T\) lies in their
plane. This includes all labels at least six, since another bond
would give a three-node principal determinant at most
\(1-3/4-1/4=0\). Thus
\[
          A^2+F(T)^2\le B^2,\qquad
          Y\le zB,\qquad Y+(\inf z)A\le zB\sqrt2 .
\]
The test in [the continuation LP](continuation_lp.hpp) uses the
retained contact only, even when the dropped contact is disjoint.
For the example it uses the general \(B=1\) without assuming the
dimension-nine statements. The [control](../../../results/compact_cwgale14_20261225.json)
exercises 50,619 and 49,896 prices, respectively, at its two maxima.
The additional [earlier comparison](earlier_turn.hpp) splits a known
length before assigning all the other walls. Each of the two closed
children keeps its own additional rows. The control widens a measured
wall and checks 14 frames and seven such splits at each maximum.

## Testing the contact with an exterior wall

During a trial the normal by which we entered a vertex, the wall
opposite the released normal and every known exterior wall all
belong to the same original diagram. In the sectional case they
belong to the same projected Coxeter diagram. A test of a proposed
label may use this vertex, the trial wall and one more known
exterior wall. A contact used as a prescribed label must be certain
under the trial. In particular, a zero requires proof of
orthogonality. The [diagram calculation](affine.hpp) treats any
uncertain pair as unavailable for a prescribed bond **or** a
prescribed orthogonality. It keeps the entire high tail.

The obstructions have the following justification. A connected
affine subdiagram has a strictly positive kernel vector. The same
combination of unit normals is future null, because it has zero
square and strictly negative pairing with the interior centre.
Its products with the other walls are nonpositive. This would give
an ideal point of the compact polytope. For induced diagrams with
only simple bonds, any diagram outside the spherical list contains
one of these obstructions. Indeed a shortest cycle, a vertex with
four independent neighbours, or two trivalent vertices connected
by a shortest path with their four terminal neighbours give affine
diagrams. In the remaining tree with one branch, increase the three
arm lengths by one and call the sorted numbers \(r,s,t\).
Nonsphericity means \(1/r+1/s+1/t\le1\), by elimination on each
arm. The arms then contain those for \((3,3,3)\), \((2,4,4)\)
or \((2,3,6)\). The other tested paths are \(6,3\), a path with
two terminal fours and simple internal bonds, and \(3,4,3,3\).
A path starting with a four, followed by simple bonds and ending
with two simple leaves at the same node, is tested as well. Each
is affine by the same elimination. The induced tests include every
required absence of a cross bond.

For the metric comparison let \(u,v\) be the two **unit** heights
and \(g\) the negative unit inner product. In the disjoint case the
perpendicular feet give
\[
    gu+v\le\sqrt{g^2-1},\qquad u+gv\le\sqrt{g^2-1}.
\]
With \(u,v\ge0\), the three nonzero vertices of this feasible
polygon are \((s,0),(0,s),(t,t)\) for
\(s=\sqrt{1-g^{-2}},\ t=\sqrt{(g-1)/(g+1)}\). Thus for
\(0\le l\le1\) the upper support for \(u+lv\) or \(lu+v\) is
\(\max(s,(1+l)t)\), and the support for \(u+v\) is \(2t\).
Both \(s,t\) increase with \(g\).

Use the upper endpoint on the disjoint part. On the meeting part
take \(l\) to be a lower bound for the cosine after rounding up to
the first possible label. The supports from the preceding section
are \(B\sqrt{1-l^2}\) and \(B\sqrt{2-2l}\), respectively. When both
parts occur, take the larger of their bounds for each form. An
enclosing interval touching one still covers the entire admissible
range since the exact parallel case is impossible. For nonnegative
heights, a scaled height divided by the **upper** endpoint of its
scale is a lower bound for the unit height. This returns the
linear inequalities to the current trial.

The [implementation](continuation_lp.hpp) tests the released
normal and each recorded exterior normal. The
[control](../../../results/compact_cwgale15_20261225.json) tests
12,515 and 12,347 diagram comparisons at the two maxima. It also
checks nine further LPs at simultaneous replacements at each
maximum. A failed attempt to extend the comparison incurs no
exclusion. All inequalities continue to use the original centre.

## Displacement from a face retaining \(E_8\)

Let \(S\) be a whole \(E_8\) component at a vertex of a compact Coxeter
chamber. Use the unit-normal Gram \(G\), its inverse \(C\), and the
nonnegative contacts \(\beta_i=-w\cdot n_i\) of any wall \(w\) outside
the component. If \(w\) touches the diagram, its squared projection
onto the span of \(S\) satisfies
\[
                 K=\beta^\top C\beta\ \ge\ k=4\cos^2(\pi/5)
                                      =(3+\sqrt5)/2.
\]
Indeed if all nonzero contacts are simple, adding \(w\) gives a connected
simply laced diagram containing \(E_8\). No finite simply laced diagram
properly contains \(E_8\). The [affine-subdiagram argument above](#testing-the-contact-with-an-exterior-wall)
contradicts compactness. Thus some \(\beta_j\ge1/\sqrt2\), including
the case of a disjoint wall. The diagonal entries of \(C\), in increasing
order, are \(4,8,12,16,24,28,40,60\). Indeed \(C_{ii}\) is twice the
Cartan determinant after deleting node \(i\), since the \(E_8\) Cartan
determinant is one. The value four occurs only at the end of the
four-node arm. An additional nonzero contact contributes at least one
to \(K\), since the inverse has nonnegative entries. It remains to rule
out a sole label four at the end of the long arm. Retain the new node,
that entire arm, the hub, and the first node of each other arm. The
resulting Gram has a positive null vector, with coefficients one at the
new node, \(\sqrt2\) along the arm and at the hub, and \(1/\sqrt2\) at
the two leaves. Compactness again excludes it.

If the component has exactly one complementary direction and the two
end walls of its edge are perpendicular to \(S\), there is a second
lower bound. Write \(L\) for the actual length of the edge. For any
\(w\) contacting \(S\), project its normal off \(S\). The result \(P\)
has square \(1-K<0\) and is future pointing by its pairing with any
point on the edge. Its normalization lies on that edge. In fact,
\(P=w+N_SC\beta\) has nonpositive product with every other wall outside
\(S\), and its product with \(w\) is \(1-K<0\). If the normalized
point divides the edge into lengths \(t,L-t\), the two endpoint
wall contacts are \(\sqrt{K-1}\sinh t\) and
\(\sqrt{K-1}\sinh(L-t)\). At least one is positive and hence at least
one half. Consequently \(K\ge 1+1/(4\sinh^2 L)\). The calculation uses
this price only at a known closure with a certified upper bound on
\(\tanh L\), after checking orthogonality at both ends.

Write \(k_0\) for either lower bound or their maximum when both apply.
For any point \(Y\) on the \(E_8\) face and any unit dual \(U_i\) of
its eight normals, the [tube comparison](projections.md#moving-perpendicular-to-two-faces-at-the-same-time)
allows \(a^2=1-1/k_0\). The point \((Y-aU_i)/\sqrt{1-a^2}\) satisfies
every wall. For a wall contacting \(S\), Cauchy bounds the spatial
contribution by \(a\sqrt K\le\sqrt{K-1}\le-w\cdot Y\). Perpendicular
walls retain their signs and the defining walls satisfy duality.

A direction can admit a longer displacement. For each possible heavy
contact \(j\), put \(b=\max(k_0,C_{jj}/2)\) and
\(u=(C_{jj}-C_{ji}^2/C_{ii})/2\). The true squared projection \(K'\)
after deleting \(i\) is at least \(u\), by inverse positivity for that
principal subdiagram. The squared component of \(w\) along \(U_i\)
is \(K-K'\). If \(u\ge1\), this wall allows every \(a<1\). Otherwise
it allows \(a^2\le(b-1)/(b-u)\), since \((K-1)/(K-u)\) increases
with \(K\) for \(u<1\). The minimum over the possible \(j\) covers
every wall. Applying the original functional to the displaced point
gives \(F(Y)\le\sqrt{1-a^2}+aF(U_i)\). This linear inequality also
holds with \(Y\) at another endpoint or a certified point along the
same face, using the same centre.

The [vertex calculation](shift.hpp) recognizes only a whole component
with certified zero and simple products and the three arm lengths
\(1,2,4\). The [tube calculation](tube.hpp) retains the other component
prices. The [positive control](example.hpp) tests the rows at both
\(E_8\) vertices of the stored eight-dimensional chamber, all six
exterior-wall incidences there and the short-edge comparison at the
perpendicular edge of that chamber. No bound on facet counts or
restriction on the orders of other bonds enters this argument. The
geometric comparison and its implementation await independent review.

## A disjoint opening at the long tip of \(D_9\)

Consider the remaining nine-dimensional test in which \(p\) has incident
type \(D_9\), and the opposite \(w_1\) of the long tip \(n_1\) is disjoint
from \(n_1\) with \(y_1\ge7/8\). Write \(S=D_9-\{n_1\}=D_8\).
The inverse of the unit \(D_9\) Gram has \(C_{11}=2\) and
\(C_{1j}/2=1\) on the stem and \(1/2\) on the two fork leaves. Any
additional contact of \(w_1\) would therefore give \(\rho\ge1/4\) and
\(y_1<1/(1+\rho)\le4/5\), by the [opening formula](coverage.md).
Thus \(w_1\perp S\). The edge retained by \(S\) joins \(p\) to a
vertex \(q\) of type \(D_8+A_1\). Its length \(L\) satisfies
\(\cosh L=\sqrt2/y_1\), whereas the hyperplanes \(n_1,w_1\) have
separation with cosine \(1/y_1\).

For an exterior wall \(w\) contacting \(S\), other than its two end
walls, put \(D=G_S^{-1}\), \(\beta_j=-w\cdot n_j\), and
\(K=\beta^\top D\beta\). Then \(K>1\). A positive last Gram pivot
would put \(w\) through a third vertex of this edge, by projecting an
interior point onto the positive definite intersection and using
simplicity. At a zero pivot the projected normal gives a feasible
ideal point. The projection cannot vanish, since this would express
\(w\) as a nonpositive combination of the normals of \(S\), contradicting
its negative product with an interior point. If all the nonzero
contacts were simple, the enlarged connected nonspherical diagram
would contain an affine subdiagram, which is impossible in a compact
chamber. Some \(\beta_j\ge1/\sqrt2\).

In fact \(K\ge4\cos^2(\pi/5)\). The inverse diagonal of this \(D_8\)
is two at its long tip \(l\), and at least four elsewhere. Its
entries in the row at \(l\) are two on the stem and one on the
fork leaves. These entries follow from the usual \(D_8\) simple
roots or direct multiplication. A sole label four at any node gives
an affine fork, using the simple path to the hub and the first node
of each other arm. Its positive null vector is the same as in the
\(E_8\) calculation. A sole heavy contact off the long tip thus costs
at least \(4\cos^2(\pi/5)\). With a heavy contact at the long tip and
a second contact, the two diagonal terms and their cross term cost
at least \(1+1+1/\sqrt2\). With a heavy contact off that tip, a
second contact at the tip costs at least \(2+1/2+1/\sqrt2\), and a
second elsewhere at least \(2+1\).

For a sole contact at \(l\), the \(S\)-components of \(w,n_1\) are
parallel with respective norms \(\sqrt K,1/\sqrt2\). Their projections
onto the line's Lorentz plane are respectively future timelike of
norm \(\sqrt{K-1}\) and spacelike of norm \(1/\sqrt2\). The first
projects to a point at distance \(t\in[0,L]\) from \(p\), since
normalizing it satisfies every wall as in the preceding projection
argument. Thus \(w\cdot n_1\le0\) gives
\(\sqrt{K-1}\sinh t\ge\sqrt K\). As \(\sinh^2L\le79/49\), this
requires \(K\ge79/30>4\cos^2(\pi/5)\). In particular, if the
second wall closes the long tip of \(S\), is perpendicular to
\(n_1\), and has finite opening, it cannot be pure on \(S\).

There is an exact restriction on this last branch. Put \(W=w_2\)
and \(\gamma=-W\cdot n_2\). Adding \(W\) to \(S-\{n_2\}=D_7\)
gives a spherical replacement. Since the pure case was excluded,
the only possibilities are a simple attachment at the long tip,
giving \(D_8\), or at one of the fork leaves, giving \(E_8\).
This exhausts the connected spherical extensions of \(D_7\) by one
node. Thus \(1/\sqrt2\le\gamma<1\), as the heavy contact must
be at \(n_2\). For the two attachments respectively write
\((c,u)=(1/2,1/2)\) or \((1/4,7/8)\). The last coordinate in
the orthogonal decomposition of the \(D_8\) projection along the unit
dual of \(n_2\) is \(P=(D\beta)_l/\sqrt2=\sqrt2(\gamma+c)\) in
absolute value. Its squared norm on \(D_7\) is \(u\), so \(K=P^2+u\).
The assumption \(W\perp n_1\) now gives \(\sqrt{K-1}\sinh t=P\).
Consequently its contact with \(w_1\) is
\[
 g=\sqrt{K-1}\sinh(L-t)
  =\sinh L\sqrt{2P^2+u-1}-P\cosh L
  <P(\sqrt2\sinh L-\cosh L)
  \le 3(\sqrt{79}-8)/7<1/2 .
\]
Here \(P\le3/\sqrt2\), and the parenthesized factor is positive
and increasing on the range in use. The spectrum forces \(g=0\),
so \(t=L\) and
\[
             y_1^2=\frac{2(P^2+u-1)}{2P^2+u-1}.
\]
For either \((c,u)\) the ratio increases with \(\gamma\). Substituting
\(1/\sqrt2\) and one gives \(19/20<y_1<99/100\). For each actual
finite label the formula specifies \(y_1\) itself, including the two
separate choices of attachment. All labels in an unbounded finite
tail remain permissible in the interval evaluation. Thus a finite
second wall cannot occur at any \(y_1\in[7/8,19/20]\) or at any
\(y_1\ge99/100\) in the indicated branch. The two attachment ranges
also leave a gap. At the long attachment the upper squared endpoint
is \(16/17<(971/1000)^2\). At a fork attachment the lower ratio at
\(\gamma=1/\sqrt2\) exceeds \((98/100)^2\). This also excludes
\([971/1000,98/100]\).

Write \(U_1\) for the original unit dual of \(n_1\), and \(V_i\)
for a unit dual in \(S\). For \(Y(s)=\cosh(s)p-\sinh(s)U_1\),
\(0\le s\le L\), consider \((Y(s)-aV_i)/\sqrt{1-a^2}\).
Choose the directional \(a\) by the preceding heavy-contact formula
with the \(D_8\) inverse, \(k_0=4\cos^2(\pi/5)\). Each \(w\) contacting
\(S\) other than the two end walls then satisfies the required
inequality. Walls perpendicular to \(S\), including \(w_1\), retain
their signs. The remaining test is \(n_1\). With
\(\nu_i=D_{il}/(2\sqrt{D_{ii}})\) and \(h=1/\sqrt{C_{11}}\),
it requires \(\sinh(s)\ge a\nu_i/h\). The first allowed point and
the other endpoint of the edge therefore give
\[
   uF(U_1)+aF(V_i)\ \ge\ \sqrt{1+u^2}-\sqrt{1-a^2},
   \qquad u=a\nu_i/h,\ \sinh L .
\]
Here \(\nu_i\le1/\sqrt2\), \(h=1/\sqrt2\) and \(\sinh L\ge1\).
The implementation rounds the first \(u\) upwards and the last
downwards and checks that they stay ordered. It also tests every
already assigned exterior wall directly against the stated cost floor.

The eight-dimensional example provides a lower-rank test of this
construction. At each of its two maximizing \(E_8\) vertices remove
the tip of the two-node arm. The retained diagram is \(D_7\) and the
opposite wall is perpendicular to it. Use \(h=1/\sqrt{C_{aa}}\)
for the removed axis \(a\) and the corresponding simple attachment
in \(\nu_i\). All the endpoint and directional comparisons have
the same derivation. For this test the cost floor is
\(2\cos^2(\pi/5)\), since a nonzero contact is heavy, a lone four
gives the affine fork, and every diagonal of the \(D_7\) inverse is
at least two. The control uses the actual three exterior walls and
the original centre. Its \(D_7\) instance tests the calculation,
while the stronger \(D_8\) cost uses the preceding geometric proof.
This argument and its geometric inputs await independent review.
