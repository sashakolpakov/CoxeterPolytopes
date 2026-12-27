# Simultaneous distances in one connected component

This calculation supplies local inequalities for the
[compact distance LP and SDP](compact_distances.md). It uses the
[same vector](compact_projection.md) at one farthest vertex and
the same marked corners. The dimension is nine or ten. Fix any
spherical component \(D\) of rank \(3\le r\le n\), in any chamber
in this scope. Let \(B,C=B^{-1}\) be its old Gram and inverse,
\(D_i=C_{ii}\), and \(a_j=x\cdot n_j>0\). If coefficients
\(Y_j\) and a bound \(b\) give \(Y^ta\ge b\), the linear
combination with any other such rows and nonnegative multipliers
has the same form. For that combination
\[
                       e_D\ge 2b-Y^t B Y .
\]
Indeed expand the squared distance from the native projection of
\(x\) to \(\sum_j Y_j n_j\). This is a quadratic form of a Gram
matrix with one unknown vector. Every row below is pointwise,
before taking the common marginal over vertices.

## Covering the wall distances

At direction \(i\) write the opposite as \(s_0p-v\). Its native
spatial part is \(\beta\omega_i+E\), where \(E\) has one finite
contact at most in each component after deleting \(i\). Two in
one component would give a cycle in the spherical replacement.
Put
\[
 \rho=\frac{E\cdot\omega_i}{D_i},\qquad
 F=E-\rho\omega_i,\qquad q=|F|^2,\qquad Q=|v_{\rm outside}|^2 .
\]
The replacement gives \(q+Q<1\). On scaling by
\(z=1/(\beta+\rho)>0\) the native part and the height become
\[
 V=\omega_i+zF,\quad s=zs_0,\qquad h=s^2=D_i-(1-q-Q)z^2 .
\]
In the old normal basis the coefficients of \(F\) are the retained
inverse Gram applied to the retained contacts, with a zero at \(i\).
All are nonnegative. Hence \(V\cdot\omega_j=C_{ij}+zF\cdot\omega_j\).
Only \(z\) can go to zero in the dotted contact limit
\(\beta\to\infty\). The closed interval \([0,1/(1+\rho)]\) covers
all dotted values. For the finite labels a last interval
\([\cos(\pi/(M+1)),1]\) covers the tail, with \(M\ge6\).

To determine the native spherical deletions first ignore \(Q\).
The native union is nonspherical by (3b) of the projection notes
and its proof. On any retained subset there is a cycle if two
contacts land in the same connected component. Otherwise the sign
test is the comparison with one of the sum of retained contact
squares times the corresponding inverse diagonals. Labels at least
seven can all be tested at seven for this sign. A retained
nonsingleton has inverse diagonal at least \(4/3\), so one such
contact already exceeds one. At an isolated node any additional
contact makes the sum exceed one, while a single finite one
costs less than one. A cycle of simple bonds alone is affine.
Every minimal nonspherical subdiagram must be Lannér and have at
most five nodes. It includes the new wall and \(i\).
To find them all, delete old nodes greedily while nonsphericity
persists. After finding a minimal set, every other minimal set
misses one of its elements. Recurse on those deletions. The
intersection of the resulting old parts gives exactly the
directions with a spherical native deletion. A dotted contact
has just the minimal old part \(\{i\}\).

For \(Q<3/4\) the [component calculation](compact_projection.md)
covers the outside costs by their possible individual contributions
and total ranks. There are at most two outside contacts. If \(Q\ge3/4\)
then \(q=0\), and closed intervals cover the whole remaining range
up to one. The tests allow every other component of total rank at
most \(n-r\). For \(Q>0\) some native spherical deletions can be
lost. We retain both possibilities when the inequalities are
inconclusive.

For \(A_j=V\cdot U_j\), the wall closes \(j\) exactly if \(A_j>s\).
Indeed the retained projection then also gives a feasible endpoint
by (3) of the projection argument or directly by projecting off
the wall and all retained old normals. Conversely closure requires
this strict inequality. Equality would give a feasible null vector.
When it closes, \(t_j=s/A_j\), and when it does not, \(t_j\ge A_j/s\)
by shadow comparison. Each is a lower bound on \(X_j\) after applying
\(J\). An energy cap \(e_D<b\le1\) bounds all \(t_j^2\)
by \(4b/(1+b)^2\). In addition the interior inequality (3b) gives
\(x\cdot V<\sqrt{h-z^2Q}\).

## Two more linear comparisons for each wall

Clear the foreign old normals from the scaled wall, obtaining
\(d=sp-V\) with squared norm \(\sigma=z^2(1-Q)\).
This adds a nonnegative combination of those normals. For a minimal
nonspherical native old part \(L\), let \(G\) be the orthogonal
projection of \(V\) onto the span of the old normals in \(L\).
Then \(w=|G|^2>z^2\ge\sigma\) and \(G\) has nonnegative coefficients
in those normals. Both \(d+G\) and \(d+(\sigma/w)G\) are feasible.
Their products with the actual new wall, scaled by \(z\), are
\(\sigma-w\) and zero respectively. The old products in \(L\)
are nonpositive by projection. All remaining products are
nonpositive by acuteness, since the vectors use only actual
normals with nonnegative coefficients. Their timelike squares
therefore give
\[
 x\cdot(V-G)\ge s-\sqrt{w-\sigma},\qquad
 x\cdot(V-(\sigma/w)G)\ge s-\sqrt{\sigma(1-\sigma/w)} .
\]

When this wall closes \(i\) but does not close \(j\), put
\(A=A_i,\ B'=A_j,\ K=K_{ij},\ d'=h-(B')^2,\ L'=A-KB'\).
The displacement of the feasible point used in (3a) of the
projection argument is
\[
 \frac{d'U_i+(AB'-Kh)U_j}{sL'}.
\]
This follows by projecting the wall off the other old normals
and then projecting the point on the \(j\)-edge from (3a).
Its time comparison is the linear row
\[
 d' X_i+(AB'-Kh)X_j\ge
        s L'-\sqrt{d'\big((L')^2-(1-K^2)d'\big)}.
\]
In each interval comparison a positive old coefficient \(a_j\)
allows a row coefficient to be rounded up and its right side down.

## Two directions on different walls

For a bond or any distinct old directions with positive correlation
\(K\), let \(X_i=x\cdot U_i\). If their opposites are distinct, a
stronger linear inequality than the norm comparison is
\[
 X_i+X_j\ge \min\left(2-\sqrt{2(1-K)},\,
 (1+K)\inf_{\sqrt K\le t\le1}
 \frac{1-\sqrt{(1-t^2)(t^2-K^2)/((1-K^2)t^2)}}{t}\right).
\]
Use the two projected normals and the displacement \(y\) of
(3) in the [projection notes](compact_projection.md).
It lies in their cone. Thus \(U_i\cdot y\) and \(U_j\cdot y\)
are bounded by \(t=\max(r_i,r_j)\), since the two projected axes
are in the old cone and attain the products \(r_i,r_j\).
The projection of \(x\) also lies in the old cone by inverse
positivity on the retained normals. Hence
\(x\cdot y\le t(X_i+X_j)/(1+K)\).
For \(R>1\), comparison with \(y/R\) gives the first bound using
\(R\le2/(1+K)\), since \(R-\sqrt{R(R-1)}\) decreases.
For \(R<1\), the smaller projected radius is at least \(k/t\),
where \(k\ge K\) is the projected correlation. This gives
\(R\ge(t^2+k^2/t^2-2k^2)/(1-k^2)\), increasing in \(k\).
Use the second expression above. The lower bound is monotone in
\(K\) since the interval for the infimum shrinks. The checker
bounds this function by subdivision, using the increasing numerator
at the left endpoint and the denominator at the right endpoint.

## Radius and polygon corners

In the plane of the released axes put \(P=|\operatorname{proj}x|^2\)
and \(z=\sqrt{1-P}\) in this subsection. Project \(p-x\) to the
Lorentz span of the face and normalize to a point \(O\). It is
strictly interior to the face. Indeed the projection adds a
nonnegative combination of retained old normals, so all other
wall products remain negative. Every corner \(q\) has
\(\cosh d(O,q)\le 1/z\), with equality for \(p\).

The perpendicular feet from \(O\) to the polygon sides are on the
sides since all angles are nonobtuse and all the walls defining
the polygon have pairwise nonpositive products. Projection to a
side adds a nonnegative multiple of its projected normal and keeps
all the other inequalities. This also proves the statement for
sides not adjacent to \(p\). Let the radial line to a corner
split its interior angle into \(u,v\). In the two right triangles
at the feet, the angles at \(O\) are \(f_w(u), f_w(v)\) with
\[
 f_w(u)=\arctan(w\cot u),\qquad w=1/\cosh d(O,q)\ge z.
\]
This is the right triangle cosine rule. The function is decreasing
and convex for \(0\le u\le\pi/2\), and \(-f'_w(u)\ge w\).
The angles around \(O\) sum to \(2\pi\).

For a corner next to \(p\), keep the side shared with \(p\).
First replace its angle by \(\pi/2\) by increasing just the part
away from the shared side. The decrease in its contribution is
at least \(z\) times the increase of the angle. Put
\(s=\sinh d(O,\text{shared side})\), \(y=\cosh d(O,q)\) and
\(h=\sqrt{y^2-1-s^2}\). Its right-angle contribution is
\[
 \arctan(h/(sy))+\arctan(s/(hy))=\arctan(y/(sh)).
\]
This decreases with \(y\). We may therefore evaluate it at
\(y=1/z=\cosh d(O,p)\), getting \(f_z(u)+f_z(\pi/2-u)\)
for the split at \(p\) on that side. Use both neighbours and \(p\)
and minimize by equal splitting at \(p\). At each remaining corner
minimize by equal splitting at that corner.

Write \(m\) for the number of sides, \(K\) for the cosine at \(p\),
\(r=\sqrt{(1+K)/(1-K)}\) and \(g_1,g_2\) for the cosines at its
neighbours. Every such polygon satisfies
\[
  2\arctan(zr)+\arctan(z/r)+(m-3)\arctan z+
              \frac z2\sum_{\ell=1}^2\arcsin g_\ell\le\pi.
\]
For a quadrilateral with last cosine \(g\) replace its
\(\arctan z\) term by \(\arctan(z\sqrt{(1+g)/(1-g)})\).
For \(K=0,\ m\ge5\) this already implies
\(P\ge 2\sqrt5-4\). Indeed \(5\arctan z\le\pi\).
The endpoint angles with \(g_\ell>0\) improve that estimate.

The first two terms together increase with \(r\ge1\), by
differentiation. For lower estimates use
\(\arcsin t\ge t+t^3/6\) and \(u\ge\arctan u\) for \(u\ge0\).
The [polygon checker](../../scripts/compact_polygon.py) certifies
excluded values of \(z\) by a negative imaginary part of a product
of factors \(1+\mathrm{i}z t\) with lower bounds for the factors'
slopes. Such a sign forces the sum of the corresponding angles to
exceed \(\pi\). Every term increases with \(z\), so the entire
interval above that test is excluded.

## The same distance in every pair

For two cells \(i,j\), a tie requires the same contact support,
labels, and outside cost and a cut at both directions. For distinct
opposites the forced cuts must be disjoint and each wall has to
pass the other's shadow test. With two scaled native spatial vectors
\(V=\omega_i+zF\), \(V'=\omega_j+z'F'\), the native contact
\[
 g_0=ss'-V\cdot V'
\]
is nonnegative. It equals \(zz'\) times an allowed Coxeter contact
when at least one outside part vanishes. Otherwise it is that
quantity plus the nonnegative product of the scaled foreign spatial
parts. For integer interval evaluation use
\(V\cdot V'=V'\cdot\omega_i+z\sum F_k\beta'_k\), with \(F_k\)
the old normal coefficients and \(\beta'_k\) the scaled dual
coefficients of \(V'\). Also use the reversed formula. Above
the last individually tested cosine the entire tail is allowed.

To apply the polygon inequality, project off all old normals except
\(i,j\) and normalize. At the neighbour on the \(i\)-axis the
projected corner cosine is
\[
 g_i=\frac{\ell_i}{\sqrt{1-q_i-Q_i+\ell_i^2}},\qquad
 \ell_i=\frac{F_i\cdot\omega_j}{\sqrt{(B_{-i}^{-1})_{jj}}}.
\]
Here \(F_i\) denotes the retained vector for the wall at \(i\).
The denominator is the norm of the unscaled projected normal.
Indeed the part of \(F_i\) in this plane is perpendicular to
\(U_i\) with magnitude \(\ell_i\). The plane height is the
unscaled height divided by the same denominator. To obtain the
contact of the two normalized projections, add to the unscaled
native contact the product of the two old residuals computed with
the inverse after deleting \(i,j\), then divide by both
denominators.

Let the two plane heights be \(s,t\) and let \(g\) be the contact
of the normalized plane normals. If \(g<1\), projection of \(p\)
off both normals gives a feasible corner. The polygon is a
quadrilateral. If \(g>1\), the two sides are disjoint and the
polygon has at least five sides. The intermediate value \(g=1\)
gives a feasible null vector, impossible in a compact chamber.
The intersection or the farther common perpendicular endpoint
from (10) gives a displacement of squared length \(1-u^2\) with
\[
 u^2=\frac{1-g^2}{1-g^2+s^2+t^2+2gst}\quad(g<1),\qquad
 u^2=\frac{g^2-1}{(g\max(s,t)+\min(s,t))^2}\quad(g>1).
\]
In the second case we can also use \(u^2\le(1-K)/(3(1+K))\).
For every feasible displacement \(y\) in the face,
\(y\cdot U_i\le t_i\) and \(y\cdot U_j\le t_j\), since the
opposite normal tilts from the axis into the two-axis cone.
As before the projection of \(x\) lies in this cone. It follows that
\[
 X_i+X_j\ge(1+K)\max\left(
          \sqrt{\frac{1-u}{1+u}},\ \frac{1-u}{\max(t_i,t_j)}\right).
\]
Indeed the second term uses the displacement comparison directly.
For the first, any vector in the cone has norm at most the sum
of its coefficients. For the same reason each of the polygon
bounds \(P\ge b\) gives \(X_i+X_j\ge(1+K)\sqrt b\).

## From cells to prices

Each actual wall supplies one allowed cell for each direction,
and each ordered pair supplies a compatible pair of cells.
Consequently a cell without a possible partner at some direction
can be deleted. Iterating retains every actual choice. For a target
vector with positive old normal coefficients \(Y\), any row
\(y^ta\ge b>0\) gives
\(Y^ta\ge b\min_{y_j>0}Y_j/y_j\) since all \(a_j\ge0\).
Take the maximum for one cell, then the minimum over the remaining
cells at its direction. These rows and the pair rows have a common
vector, so the quadratic bound at the start applies simultaneously.
The same reasoning applies conditionally on any one occupied cell.
If the bound reaches the cap, that cell cannot occur below the cap.
All caps here refer to strict sublevel sets.

For an exact integer test round each row coefficient up and each
right side down at scale \(S=10^8\). Replace the old Gram by its
outward Loewner upper bound, rounding off-diagonal magnitudes down
and adding the sum of entry widths to each diagonal. The difference
is symmetric diagonally dominant with nonnegative diagonal. The
multipliers are nonnegative integers divided by \(S\). Changing
one multiplier to increase the bound is optional. At every step
the checked value is \(2b-Y^tB^+Y\) on the common scale \(S^5\).
A pass verifies an inequality for the stated component and cap.
An unresolved cell is a relaxation assignment requiring further
analysis.

## Small angles and simultaneous wall comparisons

For each inclusion-maximal old subset \(H\) containing no bad
native set, define \(G,w,\sigma\) as in the single-wall projection.
Equivalently the deleted directions form an inclusion-minimal set
meeting every bad set. If a single direction has been deleted,
the axis test already gives the corresponding comparison. With
\(\delta=\sigma-w>0\), project \(p\) off \(d+G\) and obtain
\[
           x\cdot(V-G)\ge \frac{s}{1+\sqrt{\delta/(s^2+\delta)}} .
\]
In homogeneous coordinates the point is
\(\delta p+s(d+G)\). It has zero product with the old normals
in \(H\) and the actual new wall. Every omitted wall passes
by acuteness. For \(\delta<0\) use the timelike test
\(x\cdot(V-G)\ge s-\sqrt{-\delta}\). If an interval straddles
zero use the weaker bound. Equality \(\delta=0\) would give a
feasible null vector. This accounts for finite labels close
to the dotted range without approximation by a dotted contact.

For clarity, with no other contacts a finite label \(m\) at \(i\)
gives the following inequality when the component alone and the
new wall are indefinite. Take \(H=\{i\}\) in the same projection.
The squared hyperbolic sine of the distance is
\((D_i\cos^2(\pi/m)-1)/\sin^2(\pi/m)\), and hence
\[
 e_D\ \ge\
 \frac{\sqrt{D_i-1}-\tan(\pi/m)}{\sqrt{D_i-1}+\tan(\pi/m)} .
\]
An interval containing very large labels need not be expensive
to check.

For distinct walls, remove any common set of retained normals,
including the foreign part. Write the resulting normals as
\(d=sp-U,\ f=tp-V\) with Gram entries \(u,v,-g\), the last being
the mixed entry. Put \(\Delta=uv-g^2\).
If \(u,v,\Delta>0\), set
\[
 a=vs+gt,\quad b=ut+gs,\quad L=as+bt.
\]
The point \(\Delta p+a d+b f\) has square
\(-\Delta(\Delta+L)\). It yields the row
\[
 x\cdot(aU+bV)\ge L/(1+\sqrt{\Delta/(\Delta+L)}).
\]
If \(\Delta<0,\ u>0\), the point \(g d+u f\) has square
\(u\Delta\), giving
\(x\cdot(gU+uV)\ge gs+ut-\sqrt{-u\Delta}\).
There is also the reversed test if \(v>0\).
All points pass the selected old normals by projection.
For the two selected new ones the first products vanish,
and the second products are zero and \(\Delta\), in scaled units.
All omitted original normals pass by nonnegative combinations.
An interval with undecided signs may skip these tests.

The [local checker](../../scripts/check_compact_wall_prices.py)
uses [one-wall](../../scripts/compact_wall.py) and
[joint](../../scripts/compact_wall_pairs.py) rows and
[refines distances](../../scripts/compact_wall_refine.py)
where the first bounds are insufficient. Each direction of an
actual component occupies a compatible cell. A pair must have
a compatible third cell at every other direction. Splitting the
remaining mass by one direction at a time and adding the exact
inequalities therefore gives a valid conditional price. The
alternative cells are distance or angle intervals for one
component. The incidence equations between populations are
never multiplied by a local cell variable.

The optional [compiled routine](../../scripts/compact_row_choice.c)
chooses candidate integer multipliers. The [exact check](../../scripts/compact_row_choice.py)
recomputes their common squared-norm bound from the original
integer rows. No branch decision uses the compiled score.

### Keeping the angle split and a light end

The [angle check](../../scripts/compact_polygon_sector.py) also
retains the asymmetric inequality. Write \(u\) for the tangent of
the smaller part of the angle at \(p\), divided by
\(h=\sqrt{(1-K)/(1+K)}\). Thus \(0\le u\le1\). The two tangents
are \(u h\) and \(h(1+K-uK)/(K+u(1-K))\). With
\(G_z(t)=2f_z(t)+f_z(\pi/2-t)\), the two angles \(\alpha,\beta\)
give
\[
 G_z(\alpha)+G_z(\beta)+2(m-3)\arctan z+
                   z(\arcsin g_1+\arcsin g_2)\le 2\pi .
\]
Use the far-corner refinement for a quadrilateral. The sum of
the two \(G_z\) terms decreases up to \(u=1\) by convexity and
symmetry. On each interval use its upper endpoint for the angular
sum, and its lower endpoint for
\[
 \frac{X_i+X_j}{\sqrt{P}}
    =\frac{1+K+(1-K)u}{\sqrt{1+u^2(1-K)/(1+K)}} .
\]
The latter increases with both \(u\) and \(K\). Both tangents
at a fixed \(u\) decrease with \(K\), so the two sides of the
enclosure give lower bounds for each term separately. A negative
imaginary part at one step followed by a positive one implies that
the resulting sum exceeds \(2\pi\), since every factor has argument
in \([0,\pi/2)\).

In \(A_{N-1}\) choose coordinates \(x_1,\ldots,x_N\) of sum zero,
with old normals \((e_i-e_{i+1})/\sqrt2\). Reverse the chain and
negate the coordinates if necessary so that the sum of squares
on the first \(k=\lfloor N/2\rfloor\) coordinates is at most half
of the component energy. We do this before all tests on that
component. For \(i<j\le k\) the projection to \(U_i,U_j\)
takes the three block averages through indices \(i,j,N\).
Its squared norm on the first two blocks is
\(P-(j/N)X_j^2\). Thus an energy cap \(E\) requires
\[
             P\left(1-\frac{j/N}{1+u^2 h^2}\right)<E/2.
\]
Use the lower endpoint for \(u\) and the smaller admissible \(h\).
Without the split, \(P<EN/(2(N-j))\).

The [linear comparisons](../../scripts/compact_light_end.py)
use this same orientation. For \(Y^ta\ge b\) in the old normal
basis replace \(Y_i\) at \(i\ge k\) by \((N-i)c\), where
\(c=\max_{i\ge k}Y_i/(N-i)\) or a rational upper enclosure.
Since all \(a_i\ge0\), this only increases the left side.
Writing \(Y_0=0\) and using the new entries gives
\[
 \sum_{i=1}^k(Y_i-Y_{i-1}+c)\sqrt2\,x_i\ge2b.
\]
The vector with coordinates \(\sqrt2\,x_i\), \(1\le i\le k\),
has squared norm at most \(e_D\). Also for every \(0\le t<1\)
the weighted sum of squares with weights \(1+t\) on the first
\(k\) coordinates and \(1-t\) elsewhere is at most \(e_D\).
Writing \(v_i\) for the reciprocal weights, use the dual form
\(\operatorname{diag}(v)-vv^t/\sum_i v_i\) on the zero-sum
subspace. This is just weighted Cauchy after optimizing the
constant subtracted from a row.

### Using a lower bound on a projection directly

At a node or an old bond \(I\) take the unit vector parallel to
the projection of \(x\) on the span of its axes. It belongs to
the positive cone of those axes by inverse positivity on the old
complement. Its product with \(x\) is the norm of that projection.
A pair of disjoint such supports lies on opposite sides of some
edge of the old tree. Correlations factor along the intervening
path, so the product of the two selected unit vectors is bounded
by the largest old correlation between the supports. Use one on
overlapping supports. If \(b\) bounds the products with \(x\)
from below and \(K^*\) bounds these mutual products from above,
every nonnegative vector \(w\) gives
\[
                 e_D\ge2w^t b-w^t K^*w .
\]
Use this comparison at the same time as the linear inequalities
above. It follows by expanding a squared norm and uses the actual
unit directions. It does not require \(K^*\) itself to be a
positive semidefinite matrix.

### Two consequences of the same projection

In the wall notation let \(b=X_i^2\) on a closed direction. Since
\(F\) is a nonnegative sum of retained old normals, (3b) implies
\(bD_i<h-z^2Q\). For the actual \(z>0\) this yields
\[
     Q+(1-q)b/(1-b)<h/z^2\le(1-q-Q)\,4b/(1-b)^2.
\]
Here the right inequality is the edge estimate (1). Rearranging
and using monotonicity up to 1 gives the contact constraint
\[
                 \frac{Q}{1-q}<\frac{e_D(3+e_D)}{(1+e_D)^2}.
\]
For a singleton \(b=e_D\) and \(q=0\). The right side is concave
on this interval, so any tangent line also gives a linear inequality.

Write the projection onto a pair as \(c_i U_i+c_j U_j\) with
nonnegative coefficients. Suppose \(a\ge t_i,\ b\ge t_j,\ a\ge b\).
For any feasible displacement of length \(\sqrt{1-u^2}\) in that
plane, \(ac_i+bc_j\ge1-u\) by the support comparison. Consequently
\[
 (a-Kb)(X_i+X_j)\ge(1-K^2)(1-u)+(a-b)(1+K)X_j .
\]
For another useful version let \(P\ge L^2\), with \(P\) the
squared norm of the projection, and \(\min(X_i,X_j)\ge m\).
In the intermediate range \(KL\le m\le L\sqrt{(1+K)/2}\) use
\[
 X_i+X_j\ge(1+K)m+\sqrt{(1-K^2)(L^2-m^2)}.
\]
Indeed if the smaller coordinate is already at the upper threshold,
its double suffices. Otherwise insert it in the formula for \(P\)
and use that the larger coordinate is on the increasing branch of
the quadratic. The resulting sum increases up to the threshold.
For smaller \(m\) use \((1+K)L\), and above the threshold use
\(2m\). The piecewise bound is nondecreasing in \(K\).

In each optional bisection pass the two closed halves of a dotted
interval cover its parent. A daughter pair may inherit only
exclusions already proved for its two parents. All other tests use
the daughter intervals.

### A chord for each two-direction condition

Let \(P\ge p^2\) on two directions and take \(k\le K\).
For \(X=X_i,\ Y=X_j\), the expression
\((X^2+Y^2-2cXY)/(1-c^2)\) decreases up to \(c=K\), because
\(X\ge K Y\) and \(Y\ge K X\). Thus
\[
 Y\ge r(X)=kX+\sqrt{(1-k^2)(p^2-X^2)}\qquad(X\le p).
\]
Also \(X,Y\ge Kp\). Given respective lower bounds \(a,b\),
first raise them to \(kp\) if needed. If \(a,b<p\) and
\(u=r(a)-b,\ v=r(b)-a\) are positive, the chord inequality is
\[
                  u(X-a)+v(Y-b)\ge uv .
\]
Indeed \(r\) is concave, \(r(r(b))=b\) for \(b\ge kp\), and
above \(X=r(b)\) the claim follows from \(Y\ge b\).
Rounding \(kp\) down only requires \(r(r(b))\ge b\), which
also holds on the lower branch. One may decrease either \(u\)
or \(v\), since the left side after division by \(uv\)
then increases. In the implementation, converting a row in
the rounded old basis back to a lower bound on one \(X_i\)
costs at most the sum of coefficient errors since \(0<a_j<1\).

## A common distance to the opposite singleton

The [conditional calculation](../../scripts/compact_singleton_axis.py)
concerns a component of rank \(n-1\) with a singleton \(S\).
Suppose \(v=X_S\), \(v^2<.077\), and let \(t\) be the hyperbolic
tangent of the edge length in direction \(S\). The singleton
opposite has no foreign contact by the contact inequality, since
the cost would be at least \(1/3\). Write it as
\((tp-U_S)/\sqrt{1-t^2}\). We have
\[
        J(t)\le v<t\le T_1(v)=2v/(1+v^2)<.52 .
\]
Let \(\beta\) be the large component wall's contact with the
old singleton and \(g\) its contact with the opposite singleton.
Write \(s\) for its scaled height as before. We have \(Q=\beta^2\) and
\[
       s/z=\frac{\beta+g\sqrt{1-t^2}}{t},\qquad
       z^2=\frac{D_i}{(s/z)^2+1-q-\beta^2}.
\]
Thus the same \(t\) restricts the distances on all axes of this
component. The product \(g\) belongs to the full contact spectrum,
and it is positive when \(\beta=0\). On the other hand \(\beta\)
is finite since the old singleton is retained. For two such
opposites the native contact divided by \(zz'\) must equal an
allowed product plus exactly \(\beta\beta'\), since both
foreign vectors are on the same axis.

After projecting off all old native normals except \(i\), the
two normals in the plane are
\(sp-AU_i-BU_S,\ tp-U_S\) with \(A=\sqrt{D_i}, B=z\beta\).
Write \(N^2=(1-q)z^2\), \(G=st-B\).
If \(N^2(1-t^2)>G^2\) the feasible intersection displacement is
\(((s-Bt)/A,t)\). If the inequality is reversed, both common
perpendicular endpoints are feasible with coordinates
\[
 \left(\frac{A(1-t^2)}{s-Bt},t\right),\qquad
 \left(\frac{AG}{sG+tN^2},\frac{BG+N^2}{sG+tN^2}\right).
\]
These are the two nonnegative combinations of the projected
normals from the preceding two-wall test. Equality is impossible.
Apply (1) with the chosen upper bound on \(v\) at these points.
Use the lower bound on \(v\) in the interior condition
\(x\cdot V<s-Bv\) and in \(e_D<1-v^2\).
When a smaller cap is tested on the total, subtract the same
lower bound on \(v^2\).

### A stronger reciprocal inequality

The [reciprocal comparison](compact_distance_paths.md)
can retain the contacts. If \(\beta>0\) then
\[
 t_i^2=\frac{(s/z)^2}{(s/z)^2+1-q-\beta^2}
     \ge \frac{1}{1+ct^2},
 \qquad c=\frac{1-q-\beta^2}{(\beta+g\sqrt{1-t^2})^2}.
\]
Hence \(X_i\ge\sqrt{1+ct^2}-\sqrt c\,t\) by (1). Use upper
bounds for \(c,t\), with \(c\le3\). For \(\beta=0\) use
\[
 c=\max\left\{\frac1{1-T_1(v)^2},\
                          \frac{1-q}{g^2}-1\right\}\in[1,3].
\]
We have \(t_i^2\ge(1-t^2)/(1+ct^2)\).
If \(t_i^2+t^2\ge1\), then \(t_i^2\ge1/(1+ct^2)\) and the first
comparison applies. Otherwise use the feasible intersection as in
the reciprocal proof to get
\[
 X_i\ge\frac{1-vt}{\sqrt{1-t^2}}\sqrt{1+ct^2}-\sqrt c\,t
           \ge\sqrt{1+cT_1(v)^2}-\sqrt c\,T_1(v).
\]
For the last step hold \(c\) fixed and differentiate in \(t\).
The prefactor before the square root is at most one and its
derivative is at most \(.26/.854^3\). The derivative of the
whole expression divided by \(\sqrt c\) is at most
\[
 \frac{.26}{.854^3}Y+\frac{.52}{Y}-1,\qquad
            Y=\sqrt{.52^2+1/c}\in[.776,1.128].
\]
This convex expression is negative at both endpoints.

In particular one can use \(c=2\) unless \(q=0\) and
\((\beta,g)\) is \((1/2,0)\) or \((0,1/2)\). The two exceptions
have one common native squared norm
\(1+(1-t^2)/(4t^2)\). For different axes in these exceptional
cases let \(h=(1-t^2)/(4t^2)\). The two native spatial parts are
parallel to the respective axes. Acuteness requires
\(K(1+h)\le h+1/8\), using
\(\sqrt{h(h+1/4)}\le h+1/8\) for different choices.
Hence \(t^2\le(1-K)/(1/2+3K)\).
