# Radius estimates in dimensions seven and eight

This is a proposed strengthening of the [smaller radius estimates](../compact_native_fork.md#radius-comparisons-in-dimensions-seven-and-eight).
The geometric inputs, arithmetic and coverage still require independent review.

Fix a point in a compact hyperbolic Coxeter chamber of dimension
seven and let \(R\) be the greatest distance to it in the chamber. The target is
\[
                         \tanh^2 R\ \ge\ 3/4.
\]
As in the [five-dimensional comparison](../compact_native_fork.md#radius-bounds-in-dimensions-five-and-six),
it suffices to consider strictly interior centres. Write \(E=|x|^2\) for
the squared Klein norm at a farthest vertex \(p\). Suppose \(E<3/4\).

## Reduction by orthogonal rank

Write \(e_r\) for a component energy of rank \(r\), counting different
components of the same rank separately. Put \(p_0=2-\sqrt3\) and
\(g=\sqrt3-\sqrt2\). The following estimates are used before the
joint checks.

* Two components cost at least \(p_0\), or \(g\) if one has rank
  at least two. Five components cost at least \(.75\) by
  [packing](../compact_projection.md#packing-the-component-energies).
* The [small-rank bounds](../compact_native_fork.md#small-rank-inputs)
  are \(.09,.298,.309,.448\) on ranks two through five. Types
  \(B_4,F_4\) cost at least \(.492\). The
  [rank-six bound](../compact_native_fork.md#the-remaining-rank-splits)
  is \(.56\) in this scope.
* For the pairs \(1+3,\ 1+4,\ 2+3\) take \(.44,.448,.448\)
  respectively, using the [singleton comparison](../compact_terminal_distances.md#a-singleton-and-rank-three)
  and [pair rows](../compact_distance_marginals.md#pair-rows).
  Here \(1+4\) is only used with one other component. Two dihedrals
  of energy less than \(p_0\) each cost more than \(1/4\) apiece.

These are the lower-rank inputs used in the earlier radius proof.
Their component tests allow fewer outside normals than in dimensions
nine and ten. In particular all perpendicular-product and shadow tests
on these ranks still use the actual walls of the given chamber.

Five components cost at least .75. For four or fewer, the following
splits already give a contradiction.

| Ranks | Lower bound or obstruction |
|---|---|
| \(3+2+1+1\) | \(.44+g\) |
| \(2+2+2+1\) | \(\min(2p_0,.5)+g\) |
| \(5+1+1\) | A short opposite and a singleton would have a forbidden product |

For the last row the five would cost less than \(.75-p_0<.56\),
so it has a [pure short opposite](../compact_terminal_distances.md#a-short-wall-in-ranks-five-and-six) with squared height below .123.
A singleton costs at most \((.75-.448)/2=.151\). If its energy
is \(v\), the outside cost on this singleton wall is less than
\(v(3+v)/(1+v)^2<5/12\). It cannot touch the five.
The negative product of the two walls is positive with square below
\(.123\cdot 4(.151)/(.849)^2<1/4\), impossible.

For \(6+1\) the singleton energy is below .19. The same outside bound
is still less than \(3/7\), so the opposite is pure. The same product
argument, now with \(.123\cdot4(.19)/(.81)^2<1/4\), excludes a short
wall on the six. Its cost is therefore at least .61.

### Which old dihedral labels occur?

A rank two in \(5+2\) or \(4+2+1\) costs less than .302.
Use .448 on the five or on the pair \(4+1\). In \(3+2+2\)
the two dihedrals cannot both cost \(p_0\) or more. They cannot be
both below \(p_0\), since that would give at least \(.298+.5\).
Write them in order of increasing energy. The first costs less than
\(.75-.298-p_0<.185\), the second less than \(.75-.298-.09=.362\).
The first has a common opposite by the low-dihedral list. With outside
cost zero the old label lies in \(3,4,5,7,8,9\). A nonzero outside
cost cannot be \(1/4\) since there is no singleton. The remaining
possibilities have old label seven, one simple contact and outside cost
at least \(1/3\). Their larger squared tangent exceeds .61, whereas
\(T(.185)=4(.185)/(1+.185)^2<.53\). Hence this wall is pure.

For the remaining dihedrals of energy below \(b=.302\) or \(.362\),
separate opposites require old label three. An old label at least four
would give energy at least \(J(1/\sqrt2)=\sqrt2-1\). With a common
opposite and old cosine \(k\) the larger squared tangent is at least
\[
                         4-3/k^2
\]
when \(k^2>3/4\). Indeed a single simple contact without outside cost
minimizes the squared height and maximizes the available retained
denominator on releasing the other axis. This expression for labels
11 and 12 exceeds .74 and .784 respectively, whereas
\(T(.302)<.713,\ T(.362)<.781\). The cosine inequalities follow,
for example, by the alternating series bounds used for the original
wall contacts. It suffices to include every label from 3 to 10 in
the first two rank splits and from 3 to 11 for the second dihedral
in the third split. This is an old-label deduction only. All new
contacts retain their unbounded tails.

### Complete joint scopes

Rank four can again have type \(A,D,H\). With a rank three the
cost is below .452, with a dihedral and singleton below \(.75-g\),
and with three singletons below \(.75-3p_0/2\). In every case the
prices on \(B_4,F_4\) are too high. Each rank three can be \(A,B,H\).
On \(3+3+1\) each three costs less than \(.75-.44\) and the singleton
less than \(.75-2(.298)\). On \(4+1+1+1\) each singleton costs less
than \(.75-.309-p_0\). In \(3+2+2\) the three costs less than
\(.75-.09-p_0\). These bounds suffice to reproduce all coordinate
caps, using \(X_i^2\le e_D\) on a component \(D\).

| Ranks | Cases | Suffix on the first type |
|---|---:|---|
| \(7\) | 4 | none |
| \(6+1\) | 4 | 1 |
| \(5+2\) | 24 | \(k=3,\ldots,10\) |
| \(4+3\) | 9 | \(31,32,35\) |
| \(4+2+1\) | 24 | \(100+k\) |
| \(4+1+1+1\) | 3 | 111 |
| \(3+3+1\) | 9 | \(131,132,135\) |
| \(3+2+2\) | 162 | \(100k+h\), with low label \(k\) and \(3\le h\le11\) |

The two types of rank three are ordered in the \(3+3+1\) row,
so this table includes interchangeable cases. Each of the 239
scopes keeps all directions of a single actual vertex.

The attachment prices above follow by eliminating a rooted tree
with edge weights at least \(1/2\). For \(m\) vertices the inverse
diagonal at the root is at least \(2m/(m+1)\), by induction on
the branch sizes and subadditivity of \(s/(s+1)\) on nonnegative
integers. Multiply by \(1/4\) for the least nonzero contact cost.

## Arithmetic and coverage

All computations in this dimension turn off the global wall-height,
simple-pair and higher-dimensional face bounds. The normal projection
bound \(Q\le E\) for a spherical intersection is valid by projecting
the original centre onto that intersection. The calculation never
uses its own radius conclusion as an input.

The [first record](../../../results/compact_cw57_20261223.json)
covers 74 of its 77 cases. It reached the time limit on a singleton
beside \(A_6,D_6,E_6\). The [three longer checks](../../../results/compact_cw59_20261223.json)
cover exactly these three cases. The [two-dihedral record](../../../results/compact_cw58_20261223.json)
covers the other 162. Every credited scope has mask 127, no first-wall
restriction, zero open boxes and status `COVERED`.
The [earlier calculation at .71](../../../results/compact_cw48_20261223.json)
is unnecessary for this test.

The [scope audit](../../../scripts/check_compact_wall_scope.py)
checked the full table of types, masks, controls and matching source
digests across all three records. It [found no uncovered case](../../../results/compact_cwscope1_20261223.json)
and saved the [exact checker sources](../../../results/compact_radius7_075_source_20261223.json.gz).
This is a gzip-compressed UTF-8 JSON map from repository paths to
file contents. Restore these files in a separate checkout for replay.
Use the command arrays in the three logs, one at a time under
the scientific watchdog. For a ledger-only comparison use the same
watchdog and the following arguments on the current scope auditor.

~~~sh
scripts/check_compact_wall_scope.py --dimension 7 --energy 7500 --b7 750 \
  --archive results/compact_radius7_075_source_20261223.json.gz \
  results/compact_cw57_20261223.json results/compact_cw58_20261223.json \
  results/compact_cw59_20261223.json
~~~

The `--b7` audit argument sets a maximum allowed seven-dimensional
face price on later models. In this dimension the auditor requires
that the checker was called with **no** face prices and that the
output disabled all three higher-dimensional comparisons.
The [coverage argument](coverage.md), [other endpoints](endpoints.md)
and [common perpendicular](README.md) explain the local tests.
Checking the table and the recorded arithmetic does not establish the
geometric premises or resolve the global dimension problem.

## The eight-dimensional radius test

In dimension eight the proposed target is
\(\tanh^2 R\ge .79\). Again take \(E<.79\) and keep the
original centre. For clarity, \(H(v)=4v/(1-v)^2\) bounds the
squared height of the wall across an edge of a component of
energy \(v\). Indeed \(t^2\le T(v)\) and the wall height squared
is \(t^2(1-q)/(1-t^2)\) with \(q\ge0\) the retained cost.

For six or more components, choose a nonsingleton and five others
if possible. The component price .09 and the five-component
price .75 suffice. With only singletons,
sum (6) of the [component proof](../compact_projection.md#inequalities-on-different-components)
over all pairs to obtain at least \(4p_0\). For five components, rank four or rank three can
be combined with the four-component price \(2-\sqrt2\). This leaves
\(2+2+2+1+1\). The two singletons cost \(p_0\), one dihedral costs
.09 and two others cost at least \(\min(2p_0,.5)\), since among three
dihedrals two must both be below \(p_0\) or both reach it.

For four or fewer components the immediate exclusions are as follows.

| Ranks | Price |
|---|---|
| \(6+1+1\) | \(.56+p_0\) |
| \(5+1+1+1\) | \(.448+3p_0/2\) |
| \(3+3+1+1\) | \(2(.44)\) |
| \(3+2+2+1\) | \(.44+\min(.09+p_0,.5)\) |
| \(2+2+2+2\) | at least \(3p_0\) if three reach \(p_0\), at least .84 if three are below, at least \(.5+2p_0\) otherwise |

**A five and a three.** The five costs less than .492 and has a
pure short wall of squared height below .123. The three costs less
than .342. Its [pure selected wall](../compact_native_fork.md#small-rank-inputs)
has squared height less than .964. The squared product would lie
strictly between zero and \(1/4\).

**A five, a dihedral and a singleton.** Again the five has a pure short
wall since its energy is below \(.79-g<.56\). If the singleton costs
less than .17, it cannot touch the five because its outside cost is
less than \(.17(3+.17)/(1+.17)^2<5/12\). Its squared product with
the short wall is positive and less than \(.123 H(.17)<1/4\).
Otherwise the dihedral costs less than .172. Its common wall must
be pure. The least larger squared tangent with an outside contact
in the low table occurs with data \((7,3)\) and cost \(1/4\),
and is above .53, whereas \(T(.172)<.51\).
This time use \(.123 H(.172)<1/4\).

### The remaining products in dimension eight

We still use the [small-rank prices](../compact_native_fork.md#small-rank-inputs)
and the [rank-seven component price](../compact_native_fork.md#the-remaining-rank-splits),
with their original outside ranks. On \(7+1\) the singleton costs
less than .09 and must be pure by the outside cost estimate.
On \(6+2\) the dihedral costs less than .23. Its common wall cannot
touch the six since \(3/8<3/7\). The six cannot have a short wall by
\(.123 H(.23)<1/4\), hence costs at least .61.

Whenever a four remains, it costs less than .492. Against another
four the price of the latter is .309. Against a three and singleton
use .44 on the pair, and against two dihedrals use at least .357.
Against \(2+1+1\) sum the three pair prices and halve to obtain
\(g+p_0/2>.451\). These calculations leave \(A_4,D_4,H_4\).
In the latter split the dihedral costs less than
\(.79-.309-p_0<.214\) and has a common wall, which can meet an
outside normal. Either singleton has at most \(.79-.309-g\).
Against a four and a three a singleton costs less than
\(.79-.309-.298\), while \(1+4\) leaves less than \(.79-.448\)
on the three.

For \(4+2+2\), precisely one dihedral is below \(p_0\). Its price
is below .214, the other below .391. The low wall must be pure
since an outside contact costs at least \(1/3\) and gives squared
tangent above .61, while \(T(.214)<.59\). On the other dihedral
the old label is at most 12. Separate opposites would cost at least
\(\sqrt2-1\) for any label from 4 on. With a common opposite use
\(4-3/\cos^2(\pi/13)>.81>T(.391)\). For \(3+3+2\) the dihedral
costs less than .194 and again its common opposite must be pure.
Each three costs at most \(.79-.298-.09\).

The following counts keep both orders of interchangeable factors.
The old low labels are always \(3,4,5,7,8,9\). In the input, \(I k\)
means \(I_2(k)\).

| Ranks | Cases |
|---|---:|
| \(8\) | 4 |
| \(7+1\) | 4 |
| \(6+2\) | 24 |
| \(4+4\) | 9 |
| \(4+3+1\) | 9 |
| \(4+2+2\) | 180 |
| \(3+3+2\) | 54 |
| \(4+2+1+1\) | 18 |

The [first 50 cases](../../../results/compact_cw61_20261223.json)
are the four connected cases, the four singletons, the 24 rank-six
pairs and the first two rows with rank four. The five timeouts at
\(A_8,D_8,A_7+A_1,D_7+A_1,E_7+A_1\) all closed on a
[longer check](../../../results/compact_cw63_20261223.json).
The [remaining 252](../../../results/compact_cw62_20261223.json)
closed in a single batch. The [coverage audit](../../../results/compact_cwscope2_20261223.json)
found no uncovered case, using the same rules as in dimension seven
and full mask 255. The [source archive](../../../results/compact_radius8_079_source_20261223.json.gz)
uses the same format. The auditor takes the following arguments.

~~~sh
scripts/check_compact_wall_scope.py --dimension 8 --energy 7900 --b7 750 \
  --archive results/compact_radius8_079_source_20261223.json.gz \
  results/compact_cw61_20261223.json results/compact_cw62_20261223.json \
  results/compact_cw63_20261223.json
~~~

In particular the wall search in dimension eight does not use the
seven-dimensional radius conclusion. The input bounds on a component
of rank seven are the independent component comparisons cited above.

## A calibration from a real chamber

The [stored Bugaenko chamber](../../../data/known_examples/bugaenko_compact_h8.json)
gives a useful upper limit on any proposed eight-dimensional
radius floor. Put \(\phi=(1+\sqrt5)/2\). Its two vertices \(p,q\)
numbered 32 and 33 in zero-based order have eight incident walls
of type \(E_8\). They share an \(A_7\) path. Their two remaining
unit walls have inner product \(-\phi\) and simple contacts with
the third and fifth nodes of this path, respectively.

Completeness of the list can be checked without a classification
of examples. Take the affine slice \(-c\cdot Y=1\) for the given
strict interior vector \(c\). Each listed ray satisfies all eleven
half-spaces and meets eight independent walls. For every deletion
of one of these eight, a second listed vertex shares the other seven.
Thus the eight tangent rays are generated by the edges to these
neighbours. Were some feasible point in the slice outside the convex
hull of the list, strictly separate it by a linear function.
At a listed vertex maximizing that function on the list, it
cannot increase on any of the tangent rays, a contradiction.

For the inverse of the unit Gram of the common path,
\(C_{33}=C_{55}=15/4\) and \(C_{35}=9/4\). Projecting off the
path therefore leaves two normals of squared length \(1/16\)
and product \(-\phi-9/16\). In the Lorentz plane of their common
edge this gives
\[
            \cosh d(p,q)=16\phi+9.
\]
Every enclosing ball must have radius at least \(d(p,q)/2\).
The [exact calculation](../../../scripts/check_compact_wall_example.py)
tests the midpoint against all 41 vertex rays in \(\mathbb Q(\sqrt5)\),
using squared positive quantities before comparison. Exactly three vertices attain the
maximum, namely the two endpoints and vertex 0. Convexity along segments then gives
the same bound on the whole chamber. Its optimal radius satisfies
\[
             \cosh^2 R=8\phi+5,\qquad \tanh^2 R=8\phi-12 .
\]
This is approximately \(0.944272\) for the squared tangent.
The midpoint is on the boundary. Taking centres on the open segment
from it to any strict interior point shows that the same value is
the infimum for strict centres. Thus the chamber gives an upper
limit on the universal radius floor. Whether it is extremal among
all chambers is a separate question.

### Which vertices can be farthest?

There is a useful distinction between a boundary centre and any
strict centre. In the example only \(p,q\) can maximize a distance
functional from a strict centre. Let \(v\) be any of the 38 vertices
other than these two and vertex 0, using unit representatives.
The calculation supplies one rational number \(r_v\in[0,1]\) with
\[
       -z\cdot v < -z\cdot\big(r_v p+(1-r_v)q\big)
\]
for each of the 41 rays \(z\). Test both positive sides after
squaring. The representatives for \(p,q\) have equal norms
before normalization, so this check stays in the quadratic field.
The same inequality holds on the whole positive cone generated by
these 41 rays. Its right side is bounded
by the larger of the two endpoint values.

For vertex 0 take its unit representative \(w\). The two products
\(-p\cdot w,-q\cdot w\) both equal \(8\phi+5\). Hence
\((p+q)/2-w\) is orthogonal to \(p,q\) and lies in the span of
the seven shared walls. Its products with their outward normals
are nonnegative, with one strictly positive at wall 4.
Inverse positivity writes it as a nonzero nonnegative combination
of these normals. Its height with respect to a strict centre
is strictly positive. Thus the third contact on the smallest
enclosing ball cannot maximize the distance from a strict centre.

The [control record](../../../results/compact_cwe8_20261223.json)
also checks the two farthest vertices at a strict centre with
\(8\phi-12<E<0.94428\). It exercises the same wall comparisons,
including recovery after two of the opposite walls have been hidden.
An earlier [two-contact test](../../../results/compact_cwe6_failure_20261223.json)
failed because vertex 0 ties at the boundary centre.
