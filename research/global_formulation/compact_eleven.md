# A separate compact comparison in dimension eleven

Excluding dimension ten alone would leave an odd-dimensional
possibility. Indeed, projecting a chamber of dimension eleven off a
multiple bond produces a chamber of dimension nine. This note describes
a separate test of the whole dimension eleven, without a flag hypothesis.
The tests of the geometric inputs and the final LP have different roles.
A conditional inequality becomes available only on completing the
corresponding coverage check. Independent review is pending.

## One centre and the two projections

Fix any compact Coxeter chamber of dimension eleven, a strict interior
centre, a farthest vertex \(p\) and the functional \(F\) in the
[local comparison](compact_walls/coverage.md#one-lift).
Thus \(F(p)=1\), \(F\le1\) on the chamber, and the sum of the squared
lengths of the orthogonal components of \(x\) is \(E=|x|^2<1\).
All choices below keep this same functional. Let \(S\) be spherical
of Gram \(G_S\), with unit normal columns \(N_S\) and heights
\(f_i=F(n_i)\). If its face is Coxeter and the universal radius floor
there is \(b\), then
\[
              f_S^\top G_S^{-1} f_S\le E-b .
\]
This follows by [projecting the centre](compact_face_distances.md)
off \(S\) and taking the maximum in the face. The new centre is
interior relative to the face since the other inequalities stay
strict by acuteness.

For \(S\) a **whole component** of the old diagram this price applies
to its exact energy. In particular, no component of rank three or
four other than \(A\) can occur. Such a component defines a Coxeter
face by [Borcherds' criterion in Allcock §2](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8).
Its order is too small for the exception \(D_5\). The projected floors
in dimensions eight and seven are \(17/20\) and \(4/5\).
They would require energies below \(3/20\) and \(1/5\), respectively,
whereas the component floors are \(.298\) and \(.309\).
The [six-, seven- and eight-dimensional receipts](../../scripts/check_compact_eleven_scope.py)
are replayed in their own dimensions.

For \(S\) a multiple bond at any vertex, the
[rank-two lemma](compact_walls/linear_program.md#descending-two-dimensions)
gives a compact Coxeter face of dimension nine. Use the
[arbitrary-centre floor](../../results/compact_distance_20261223/n9/retainedlp/lower.json)
\(9/10\). This use of the nine-dimensional LP does not require
nonexistence in dimension nine.

## Rank reduction

At most four components occur by the
[component argument](compact_projection.md#excluding-five-or-more-components).
Use the [capacity fourteen calculation](compact_terminal_distances.md#covering-an-unrestricted-tail)
for unrestricted outside rank up to \(14-r\). On ranks three through
eleven its prices are
\[
 .298,\ .309,\ .448,\ .505,\ .560,\ .613,\ .659,\ .700,\ .700 .
\]
In rank two use \(.09\). Every pair costs \(2-\sqrt3\) and
\(\sqrt3-\sqrt2\) applies if one rank is at least two. For two
dihedrals the [low-dihedral test](compact_projection.md#two-low-rank-two-components)
gives \(.357\), since either one costs at least \(2-\sqrt3\)
or both cost more than \(1/4\).

The four additional component floors used by this reduction are
\(.552,.692,.703,.7321\) for ranks six through nine. Each requires
the full [component calculation](../../scripts/check_compact_contact_strips.py)
with outside capacity \(11-r\) and the
[interval test](compact_wall_prices.md) on all its old types.
For a prefix test, the component and the capacity are unchanged.
Only some necessary comparisons are imposed, using every possible
opposite for each of the tested directions. In rank five use
\(.552\) on the [subdomain](../../scripts/check_compact_short_wall.py)
with every opposite of squared height at least \(1/5\). The
[short-wall argument](compact_terminal_distances.md#a-short-wall-in-ranks-five-and-six)
is independent of the ambient dimension once the outside alternatives
are covered. A lower wall is pure, with label five at an end of
\(A_5\), and has squared height \(5\cos^2(\pi/5)/3-1<.091\).
Two such walls on distinct components have a forbidden product.
Beside one short wall, use \(.18,.284,.414,.414\) on ranks one
through four by the [partner estimates](compact_terminal_distances.md#larger-partner-prices-from-the-same-short-wall).

The [rank checker](../../scripts/check_compact_eleven_ranks.py)
recomputes the small shared-wall selections with capacity \(11-r\)
and checks containment in the tables used for the
[rank pair prices](compact_distance_marginals.md#pair-rows).
It uses \(.448\) for pairs \(2,3\) and \(2,4\), and for \(1,4\)
only when there are at most three components. In this last case any
outside contact of cost exactly \(1/4\) on the four must go to the
singleton. The remaining component has rank six.

For a partition of eleven, price each singleton slot, pair and
triangle of slots. On a triangle add the three pair prices and divide
by two. Sum over disjoint sets of slots and take the best price.
Test separately with no short five and with one short five, if
available. Equal ranks may be permuted here because all the prices
are symmetric before the short slot is specified. The cases
\(3,4,4\), \(1,2,4,4\) and \(2,2,3,4\) admit an extra comparison.
Reserve \(.298\), \(\sqrt3-\sqrt2\) and \(.357\) for the other slots
respectively. If either of the last two slots costs at least \(.414\)
the sum reaches one. Otherwise both have pure shared walls
by the small selection table. Only the \(A\) types are possible by
projection. Use their actual product and the perpendicular two-axis
comparison. The [joint support calculation](../../scripts/compact_axis_prices.py)
also allows all nonnegative combinations of these corner tests on
the two components.

After these tests only ranks \(11\), \(1,10\), \(2,9\) may remain.
In the last pair the dihedral costs less than \(.2679\), so its
[low list](compact_projection.md#rank-two-below-p_0) has a common
opposite and old label \(3,4,5,7,8,9\). A positive contact to rank
nine would cost at least \(9/20\), whereas the greatest outside cost
in the list is \(3/8\). This proves purity there. No assumption on
the opposite of the lone singleton is required.

## The optional marked price

Suppose a wall \(d\) has \(F(d)\ge21/50\). Every vertex of this wall
has only simple bonds or right angles. Indeed, suppose a multiple
bond \(S\) occurs at such a vertex. For \(d\in S\) the two-dimensional
projection estimate above gives \(F(d)^2<(1-c^2)/10\) for the contact
cosine \(c\), a contradiction. For \(d\notin S\), put
\[
     u=d+N_S G_S^{-1}\beta,\qquad \beta=-N_S^\top Jd .
\]
Here \(J\) denotes the Lorentz form. The three incident walls are
spherical, \(0<|u|\le1\), and \(u/|u|\) defines a wall of the
nine-dimensional face. The induced functional there is \(F\)
divided by the maximum of \(F\) on the face. The
[dimension-nine marked comparison](../../results/compact_mr9h420v7_data_20261225.json)
therefore gives
\[
       F(d)\le F(u)<(21/50)|u|\max_{\text{face}} F\le21/50 .
\]
Both projections use only a bound valid for arbitrary centres.

Choose \(d\) with greatest height and let \(q\) maximize \(F\) on it.
Use the [two maxima and half-edge argument](compact_walls/projections.md#a-half-edge-estimate-using-both-maxima)
with \(b=21/50\), or any larger tested threshold. This uses no
assumption on the angles of the marked facet. At \(q\), each edge
inside this facet has a distinct opposite. In fact, if the same wall
closed two such axes, its products with every old wall would occur
at one of their endpoints. The enlarged diagram would have only
right angles and simple bonds. It would then be positive definite
by the [affine obstruction](compact_walls/linear_program.md#descending-two-dimensions),
which is impossible for twelve normals. Likewise a finite opposite
can only have a multiple bond to the single unmarked node it replaces.
The argument includes all possible unbounded orders on that bond.

For \(i\) perpendicular to the mark, a finite opposite across \(i\)
must attach simply to the mark and have label at least seven on \(i\).
Otherwise the triple with \(i\) and the mark would either be affine
or meet in the facet, putting a multiple bond at a vertex there.
Write \(C\) for the inverse Gram at \(q\), \(t_i\) for the edge
tangent, \(v=C\beta\) for the spatial coefficients of a unit
opposite and \(Q\) for its contact cost on deleting \(i\).
Then
\[
 t_i^2=1-(1-Q)C_{ii}/v_i^2\ge1-1/C_{ii}
\]
since \(Q\ge1/4\) and \(v_i\ge C_{ii}\cos(\pi/7)\).
The disjoint case follows from \(v_i>C_{ii}\). This adds the usual
single-axis price on the indicated directions. Every unmarked pair
has the distinct-axis comparison. For each entirely unmarked
component use the [adjacent correlation prices](compact_projection.md#a-rank-five-threshold)
for \(A,D,E\). The rounded prices on ranks two through ten are
\(.267,.317,.381,.414,.451,.474,.500,.517,.536\). With two or
more singleton components add \(.267/2\) per singleton from the
unmarked pair inequality. The marked component costs at least
\(C_{dd}b^2\).

The [facet checker](../../scripts/check_compact_eleven_caps.py)
uses all products of \(A,D,E\) of total rank eleven, with one mark
per rooted tree type. The other components can be permuted. It
records the substitutions to the frozen checker and uses the basic
facet comparison without any previously assumed ambient wall cap.
The uniform cap is used on the whole chamber only after the full
marked domain is accounted for.

## Aggregate LP and the dual at one

The [unrestricted checker](../../scripts/check_compact_unrestricted_eleven.py)
disables the flag assumption throughout the eleven-dimensional wall
comparison. Its old diagrams are the complete three large types
\(A,B,D\) in each of the three rank cases. With the six dihedral
labels this gives \(3+3+3\cdot6=24\) events. All other labels and
disjoint products are covered by the [contact domain](compact_walls/coverage.md#complete-contact-domain).
Every wall test uses one displacement and accepts only an interval
certificate on the tested sublevel. Reflection symmetries use one
ordering throughout any subdivision.

The [model](compact_eleven.py) is a new unrestricted scope. Earlier
eleven-dimensional counting models assumed a simply laced diagram.
For any hypothetical chamber put mass one on its event, assign
each slot its actual squared projected norm and sum by component
type. Use the [distance lift](compact_distances.md#distance-variables)
in each component. Dihedral labels from five on use the common
outward correlation interval. The masses of the incident polygon
corners use the [literal table](../../scripts/finite57_literal_weights_audit_20261024.py).
Each same-component corner contributes the second atom. A cross
corner assigns the literal cross weight to the fourth atom and the
balance to the first. All contextual terms require rank above eleven.
The equalities for all 26 feature coordinates retain their free
dual multipliers. There are no ideal vertices in a compact chamber.

The extension retains the counting and distance rows and adds
\(s_R-m_R\ge0\) on each completely priced event, where \(s_R\)
is the sum of slot energies. Their sum, plus the equations equating
component and slot energies and the equation \(\sum m_R-1=0\),
gives \(E-1\ge0\). This inference requires all 24 tests.
[Scaling by the squared distance cosine](compact_walls/linear_program.md#a-feasibility-test-without-a-strict-inequality)
and adding the Lorentz normalization gives the constant \(-1\).
Any assertion of a geometric bound requires independent source
review of these inputs.
