# Shared walls in a farthest-vertex comparison

These are proposed pointwise inequalities for the [compact LP](../README.md#compact-dimension-work).
Their validity, code and family coverage are subject to review.
An open interval supplies no example. A calculation on a restricted
first wall supplies no conclusion about other first walls.

## One lift

Use the [farthest vertex notation](../compact_projection.md#one-point-one-energy-budget).
The outward unit normals \(n_i\) at \(p\) have positive definite Gram
\(G\), inverse \(C\), duals \(\omega_i\), and unit duals \(U_i\).
Set
\[
   \xi_i=F(n_i)>0,\qquad F(Y)=-(p-x)\cdot Y,\qquad
   X_i=F(U_i),\quad E=\xi^\top C\xi<e\le1 .
\]
Then \(F(p)=1\), every point of the chamber has \(F\le1\), and
every actual outward wall has positive \(F\). In the application to
nonexistence take \(e=1\). A smaller \(e\) tests a radius assertion.
All comparisons in one test concern this **same** functional, including
when the working vertex changes.

For every old axis take the actual wall at the other endpoint. Identify
occurrences of the same wall. Write \(d=sp-\sum v_i n_i\) at positive
scale \(z\), so \(d^2=z^2,\ \beta_i=-d\cdot n_i,\ v=C\beta\) and
\(s^2=\beta^\top C\beta-z^2>0\). Let \(A_i=v_i/\sqrt{C_{ii}}\).
Exactly the axes on which \(A_i>s\) end on this wall. Indeed, on
clearing every old normal except \(n_i\), the projected vector is
\(sp-A_iU_i\). If spacelike, the intersection point at tangent
\(s/A_i\) is feasible by projection. If timelike, its normalization is
feasible and supplies a shadow at tangent \(A_i/s\). The excluded null
case would give a feasible ideal point. Here and below clearing a set
of incident normals adds nonnegative multiples of them by inverse
positivity. For a timelike projection check also the projected wall
itself. Its product with the projected vector equals that vector's
Lorentz square, which is strictly negative.

The closing axes of the actual distinct walls partition the old axes.
A wall cannot close axes in different components by the
[two-component comparison](../compact_projection.md#one-point-one-energy-budget).
If it closes \(i\), its deletion diagram on the other old nodes with
the new node is spherical. The full diagram is nonspherical. It contains
a minimal nonspherical set, which is Lannér by compactness. Each closing
axis belongs to that set and the new node belongs to it too. Thus there
are at most four closing axes. An edge of weight greater than one at
\(i\) makes \(i\) the only closing axis.

## Complete contact domain

On deleting \(i\) there is at most one nonzero contact per connected
component, since a spherical Gram cannot contain a cycle. Use zero,
each finite cosine through a cutoff \(M\ge6\), and the whole interval
\([\cos(\pi/(M+1)),1]\) for the remaining finite labels. Keep the
additional interval of disjoint contacts at \(i\). The finite case has
unit scale. In the disjoint case write the unscaled axial contact as
\(\mu>1\). Let \(b\) be the other contacts, zero at \(i\). With
\(S\) all old indices except \(i\), extend \(G_S^{-1}\) by zero and put
\[
 R=G_S^{-1}b,\quad q=b^\top R,\quad \rho=(Cb)_i/C_{ii},
 \quad y=1/(\mu+\rho)\in(0,1/(1+\rho)).
\]
Use the scale \(z=y\). Block inversion gives
\[
 \beta=(1-y\rho)e_i+yb,\qquad
 v=C e_i+yR,\qquad s^2=C_{ii}-(1-q)y^2 .
\]
The closure of this parameter interval covers the entire disjoint
range. Zero here is a limit. No wall at zero scale is required. A
further common division of \(s,v,\beta,z\) by a power of two changes
none of the geometry.

The sign of each finite-label deletion is exact. A cycle is never
spherical. A cycle of only simple bonds is already forbidden by its
affine subdiagram. A label at least seven can belong to a spherical
component only in order two. A third attached node would give a
three-node path with sum of squared weights greater than one. For a
tree with labels through six, expand the determinant of twice the
Gram by matchings. The squared off-diagonal entries are
\(1,2,1+\phi,3\), with \(\phi=(1+\sqrt5)/2\).
Thus the sign can be computed in \(\mathbb Z[\phi]\) after one
squaring. Since the old part is positive definite, this last pivot
determines sphericity. The sign tests use the actual label range,
even when the closed interval for the finite tail includes one.

The [contact reduction](../compact_wall_prices.md) and the
[projection formulas](../compact_projection.md) give the individual
and two-wall rows. In particular \(F(d)>0\), and
\(X_j\ge J(\min(s/A_j,A_j/s))\) with \(J(t)=t/(1+\sqrt{1-t^2})\)
and value zero for \(A_j=0\). When \(d\) closes \(j\), also
\(X_j<s/A_j\), by inverse positivity on deleting \(j\) and \(F(d)>0\).
For a prescribed spherical face the squared normal projection of \(p-x\)
is at most \(E\). Indeed the projected centre is feasible after
normalization, and the minimum of \(F\) on the containing subspace is
the timelike length of that projection. Radius improvements are used
only for a Coxeter face under the stated hypotheses.

For distinct walls the number \(\Delta=ss'-\beta^\top v'\) lies
in \(zz'\) times the contact spectrum. To restrict a dotted parameter
\(y\), write \(P=v'_i,\ L=R^\top\beta'\). A contact \(g\) requires,
before extra rescaling of the first wall,
\[
 s'\sqrt{C_{ii}-(1-q)y^2}=P+(L+gz')y .
\]
The right side is nondecreasing for positive \(y\). Squaring gives
a quadratic with nonnegative leading and linear coefficients and
right side \(C_{ii}(s')^2-P^2\). This right side is strictly positive.
The positive root decreases with the two coefficients and increases
with the right side. Enclose it separately for each finite contact.
For all larger contacts together take the interval from zero through
the upper root at the first remaining cosine. If the old supports
are in orthogonal components, the actual contact is positive since
both times are positive. In that case skip the zero-contact root.

## An adjacent corner on the small component

Suppose the opposite on the small component has no contact on the
large one. At a small endpoint \(q=(p-aU_i)/\sqrt{\rho}\),
\(\rho=1-a^2\), all the large normals are unchanged.
Take any distinct large opposite \(d\). Clear the new small incident
normals and any subset of the unchanged large normals. Write \(W\)
for the remaining spatial vector in the large component,
\(M=|W|^2\), and \(A=s-aA_i>0\). The projected wall is
\[
                       d'=(A/\sqrt\rho)q-W .
\]
If this is spacelike, project \(q\) onto the wall. If timelike,
normalize \(d'\) itself. The cleared walls have product zero.
The original wall \(d\) has product zero in the first case and
strictly negative product in the second. For every other wall use
acuteness, the nonnegative clearing coefficients and feasibility of
\(q\). A null vector is excluded by compactness as above.
We obtain the feasible displacement
\[
 y=aU_i+\frac{\rho A}{h}W,\qquad h=\max(\rho M,A^2).
\]
The segment from \(q\) permits shortening the second displacement.
In particular the following linear comparison does not divide by a
small difference of norms:
\[
             ahX_i+\rho A\,x\cdot W
                \ \ge\ h-\sqrt{h\rho\,|\rho M-A^2|}.
\]
This applies also to a large opposite with a small contact. The
time \(A\) retains that contact. Both vertices use the same \(X_i\).

## From intervals to a linear certificate

On a closed parameter box write each row as \(a\cdot\xi\ge b\).
Round every coefficient of \(a\) up and \(b\) down, using \(\xi\ge0\).
A sum with nonnegative integer weights gives \(v\cdot\xi\ge h\).
The exact test is
\[
                        h>0,\qquad h^2\ge e\,v^\top Gv .
\]
This excludes the whole box by Cauchy and \(E<e\). The
[proposal routine](../../../scripts/compact_active_set.c) can only
suggest weights. The [checker](price.hpp) evaluates the inequality
again with integers and outward bounds. A positive common scaling
followed by the same one-sided rounding preserves the implication.
One may increase a coefficient using \(\xi_i\ge0\). For a proposed
increase \(c\ge0\) at position \(i\), the change in the upper bound
on the squared norm is at most \(2c(Gv)_i+c^2\) with the inner product
rounded upward. An unsuccessful comparison yields no exclusion.

At any node keep all remaining cells on every unassigned axis. A row
that holds for a fixed cell holds throughout that alternative. For
rows with the same left side take the least lower bound over all
alternatives on an axis. An upper bound can also be tested by
contradiction, rejecting it only if every alternative fails under
that extra row. To restrict an interval on a selected wall, intersect
over the remaining axes the hulls of their possible supports.
A genuine lift survives these operations. Subdivision covers both
endpoints of a split, or skips only gaps excluded by the contact test.
A branch on an uncovered axis keeps **every** surviving cell covering
that axis. Thus exhaustive closure follows by induction on the branch
tree. A resource cutoff or open leaf never gives an exhaustive result.

## Propagating a price back to every wall distance

Even an insufficient Cauchy price can shrink several distance intervals.
Given a nonzero combination \(v\cdot x\ge h>0\), let
\(a=h/|v|\), \(V=v/|v|\) and \(k=U_i\cdot V\). For \(a\le\sqrt e\)
the possible values of \(X_i\) lie in a spherical cap. When \(k\ge0\)
its lower endpoint is at least
\[
          ka-\sqrt{(1-k^2)(e-a^2)} .
\]
The upper endpoint is at most
\(ka+\sqrt{(1-k^2)(e-a^2)}\) if also \(k\le a/\sqrt e\).
To see this, split both \(x\) and \(U_i\) along \(V\), apply
Cauchy on the complement and minimize or maximize over
\(a\le x\cdot V\le\sqrt e\). The stated hypotheses place
the relevant extremum at the lower endpoint of that interval.
Decreasing \(a\) is safe, with the upper-endpoint hypothesis
tested using this smaller value. In the code \(v\) is in the old
normal coordinates, so its product with \(U_i\) is \(v_i/\sqrt{C_{ii}}\).
All multipliers and rounding are handled as in the preceding price test.

Write \(l_i\le X_i\le h_i\) for the resulting bounds. For a dotted
contact at \(i\), before any common rescaling we have
\(t_i^2=1-(1-q)y^2/C_{ii}\). As \(J(t_i)\le X_i<t_i\), it follows
that
\[
 \sqrt{\frac{C_{ii}}{1-q}}\frac{1-h_i^2}{1+h_i^2}
        \le y \le \sqrt{\frac{C_{ii}(1-l_i^2)}{1-q}} .
\]
For any \(j\ne i\), this wall casts a shadow of tangent \(A_j/s\).
Using the upper bound \(h_j\le1\) gives
\[
    (C_{ij}+yR_j)^2 \le
      \left(\frac{2h_j}{1+h_j^2}\right)^2 C_{jj}
                       \big(C_{ii}-(1-q)y^2\big).
\]
The left side is nondecreasing and the right side nonincreasing.
This is another instance of the same positive root enclosure.
A contact or support test on a temporary subset of the linear
inequalities can only discard a box when those retained rows alone
certify the exclusion. All prices used in this step apply to the
same conditional set of wall choices.

### Conditional intervals across different choices

A possible closing wall on a still unassigned edge gives one set
of linear inequalities. Even if its price does not reach \(e\), the
preceding calculation gives an interval for every \(X_j\). A failed
calculation supplies the full interval \([0,1]\). For each edge take
the interval hull over all its surviving choices, and then the
intersection over the different edges. Each true assignment has one
wall on every edge and uses the same \(X_j\) each time. Hence the
resulting bounds can be imposed before choosing any of the walls.
When an interval is subsequently split for temporary tests, only its
original unsplit enclosure is used for this purpose.

### Dividing a family into shorter checks

A subdivision refers to the **actual wall closing an original edge**.
It uses the orientation fixed in advance by the comparisons of
truncated labels. Unspecified entries are left free. In a token of
the form \(iT d\), \(i\) is the one-based edge number and the last
digit \(d\) selects the indicated test (one) or its complement (zero).
The test can ask if the wall has a finite opening (\(F\)), has just
one contact with the old walls (\(P\)), contacts old wall \(j\)
(\(Cj\)) or has finite opening label at most \(m\) (\(Lm\)).
For \(Yk\) split the original dotted parameter at \(k/16384\) using
two closed intervals, with the lower interval selected by one.
Finite openings have parameter one. A comma denotes intersection.

The [subdivision code](stratum.hpp) applies these tests before
eliminating any alternative. Each successful part has its own status,
distinct from full coverage. The [auditor](../../../scripts/check_compact_wall_scope.py)
requires either closure of the original family or a complete binary
tree of such parts at a common label cutoff and common checker hashes.
At each internal node the two subtrees use opposite answers to the
same test. A covered parent already suffices. An unsupported branch,
a timeout or a test with a restricted initial wall supplies no proof.
For symmetry, choose the least truncated label tuple on the actual
diagram among the stated permutations. This same tuple is used over
the whole tree. Omitting a symmetry test on a part can only enlarge
the required domain.

### Support on a second edge

While testing one wall \(a\) closing \(i\), there must still be
some opposite on any edge \(j\) not closed by \(a\). Among the
choices on \(j\), retain every cell \(b\) with disjoint closing
axes whose contact with \(a\) can have an allowed value. For this
test intersect the distance interval of \(a\) with the possible
intervals for its contact with \(b\), then take the hull over
\(b\). The genuine parameter survives. Take also the minimum
of the bounds on each \(X_k\), the maximum upper bound on \(X_j\)
and the minimum lower bound on \(X_i+X_j\). If \(a,b\) project to
disjoint sides of the polygon use at least five corners in that
alternative. All these inequalities are conditional on \(a\), and
can be used in the [conditional price test](arc.hpp) even if
other axes are omitted.

For ranks \(1+(n-1)\) and \(2+(n-2)\) in dimensions nine and ten,
the unconditional prices on the larger component are
[.773](../compact_face_distances.md#one-remaining-component-of-rank-one)
and [.7321](../compact_small_side.md#a-dihedral-with-a-single-partner),
respectively. Deduct them from the actual test threshold \(e\)
to bound the remaining squared projection. This uses no distance
from a different centre.

### Keeping the retained height in a distance interval

In the dotted chart let \(r=\sqrt{C_{ii}}\), \(f=R^\top\xi\) and
\(B=\sum_{j\ne i}b_j\sqrt{C_{jj}}X_j\). Then
\[
         f=B-\rho r X_i,\qquad s=rX_i+y(f+F(d/z))
\]
before extra rescaling. Here \(0\le\rho y\le 1\), and \(f\ge0\).
If \(\ell_j\le X_j\le h_j\), write \(B_-,B_+\) for the endpoint
values of this positive linear form. The bounds
\[
 r\ell_i+y\max(0,B_--\rho r h_i)\ \le\ s
 \ \le\ r h_i+y\big(H+\max(0,B_+-\rho r h_i)\big)
\]
follow for any upper bound \(H\) on the unit wall height. The
second bound uses \(1-\rho y\ge0\) before substituting the upper
bound for \(X_i\). The residual term in that upper estimate can
also be replaced by \(\sqrt{q(e-\ell_i^2)}\) since the original
residual is perpendicular to \(U_i\) and has squared norm \(q\).

The whole coefficient \(f+F(d/z)\) is at most \(\sqrt{(1-q)e}\).
Indeed the projected unit wall before normalizing has squared
length \(1-q\), and the normal projection onto the full spherical
set of retained walls with this wall has energy at most \(E\).
For one retained contact the [simple pair](simple_pair.md) or a
Coxeter face can improve \(e\) in this last bound. Each comparison
gives a quadratic in \(y\) with nonnegative leading and linear
coefficients after squaring, just as for the contact test.

### Local checks and speed of the price calculation

A [specialized proposal](propose.hpp) implements the same small
active set with a sparse multiplication by the spherical Gram.
A [row cache](memorize.hpp) is local to one fixed Gram and choice
of bounds. It stores only comparisons for the two indicated wall
cells. It checks the complete label and interval keys before reuse.
Neither device can certify a numerical price. All acceptances still
pass the integer comparison on the applicable rows.
The [example test](example.hpp) fixes each one of the actual
opposites in turn and presents the remaining ones without a prescribed
order. It checks that all axes survive the contact and height
restrictions and that every generated comparison retains the
known centre at its outward interval precision.
