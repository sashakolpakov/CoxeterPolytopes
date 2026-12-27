# Additional projections with the same centre

The following refinements apply only in runs that enable them.
Their geometric inputs and implementation are pending review.

## A bound that keeps the direction in the polygon

Release the original directions \(U_i,U_j\) as in the [polygon
calculation](README.md). Assume the closing walls differ. Write the
two projected, normalized normals as
\[
     C=s p-\sqrt{1+s^2}\,V,\quad D=t p-\sqrt{1+t^2}\,W,
     \quad g=-C\cdot D,\quad k=V\cdot W.
\]
The spatial vectors \(V,W\) are unit vectors in the positive cone
of \(U_i,U_j\). Indeed the two remaining products with old normals
are nonpositive after clearing, by inverse positivity. Thus \(k\ge
K=U_i\cdot U_j\). It follows from the product equation that
\[
        st\ge g+k(1+st),\qquad st\ge (g+k)/(1-k).
\]
Here \(k<1\) since the two sides are distinct and have nonpositive
product. For a feasible displacement of length \(\ell\) and direction
\(Z\), put \(h=\sqrt{1-\ell^2}\). The comparison at \(p\) gives
\[
                x\cdot Z\ge \sqrt{(1-h)/(1+h)} .
\]

For \(g<1\) use the intersection of the projected sides, found by
projecting \(p\) off both. For \(g>1\) use both feet of the common
perpendicular. The [feasibility argument](coverage.md) checks the
two selected walls explicitly, the old retained walls by construction
and every omitted wall by acuteness. The null case would give a
feasible ideal point. In the first case
\[
 h^2=\frac{1-g^2}{1-g^2+s^2+t^2+2gst}
           \le\frac{(1-g)(1-k)}{(1+g)(1+k)}.
\]
In the second case take \(s\ge t\) by symmetry and the foot
\((gC+D)/\sqrt{g^2-1}\). Then
\[
 h^2=\frac{g^2-1}{(gs+t)^2}
 \le\frac{(g-1)(1-k)}{(g+1)(g+k)}
 \le\frac{1-k}{(\sqrt2+\sqrt{1+k})^2}.
\]
Here \(gs+t\ge(g+1)\sqrt{st}\), and the maximum of the middle
expression in \(g\) is at \(1+\sqrt{2(1+k)}\). The other foot has
the same formula with \(s,t\) exchanged. For uncertain order take
the better of the two upper bounds and allow either direction.
For uncertain intersection take the larger bound over both cases
and retain only the projection and chord inequalities.

To keep a direction use its unnormalized coefficients \(a,b\ge0\)
on the two unit duals. Clearing the projected walls gives these
coefficients by taking products with the two corresponding old
normals and multiplying by the square roots of their inverse Gram
diagonals. Then
\[
        x\cdot Z=(aX_i+bX_j)/\sqrt{a^2+2Kab+b^2}.
\]
The coefficient of \(X_i\) increases with \(a\) and decreases
with \(b,K\). The coefficient of \(X_j\) has the reversed roles
of \(a,b\). The [checker](sector.hpp) uses upper bounds for both
coefficients. In the disjoint case one may apply the exact foot
formula separately to each direction as well.

## The energy perpendicular to two released directions

A proved lower bound \(b\) on the length of the projection onto
\(U_i,U_j\) also bounds the squared length of the remaining component
by \(e-b^2\). The remaining space is spanned by the old normals
with indices in \(S=\{i,j\}^c\). For every coefficient vector
\(a\) on \(S\) impose
\[
                     a^\top\xi_S\le
                     \sqrt{(e-b^2)a^\top G_S a}.
\]
The [separation test](complement.hpp) uses \(a=G_S^{-1}\xi^*_S\)
at a proposed point. Its interval calculation uses
\(a^\top \xi^*_S=a^\top G_S a\) for the outward norm. This cone
uses only comparisons in the current branch. A price from a
different choice of opposite cannot be transferred to the branch.
The chord argument in the [polygon notes](README.md#counting-the-corners-of-a-projected-polygon)
also applies after a certified cap calculation has shortened the
height intervals.

## Splitting the original energy before pricing

Two optional subdivisions use more of the same positive semidefinite
constraint. Neither changes the functional. Let \(N\) have columns
the incident unit normals and write \(x=N C\xi\). Let \(M\) be a
positive semidefinite matrix on the normal coefficients. A bound
\((C\xi)^\top M(C\xi)\le b\) gives the linear row
\[
                (C M a)^\top\xi\le\sqrt{b\,a^\top M a}
\]
for every vector \(a\). This is Cauchy for \(M\), including singular
\(M\). The [budget checker](budgets.hpp) tries fixed directions
and the old normal coefficients of the current proposed vector.
Only the resulting outward rational bounds enter a price.

### An orientation of a chain

Suppose the first component is \(A_r\). Realize its incident normals
as \((e_i-e_{i+1})/\sqrt2\) in \(r+1\) Euclidean coordinates.
Reversing the diagram reverses these coordinates and negates them.
Take the orientation in which the sum of the squares on the first
\(m=\lfloor(r+1)/2\rfloor\) coordinates is no larger than that on
the last \(m\). Weight the first \(m\) coordinates by one and the last
\(m\) by zero. Give any middle coordinate and every other component
weight \(1/2\). Then \(x\) has weighted squared norm at most \(E/2\).
The matrix of this form on the old normals has diagonal entries
\((w_i+w_{i+1})/2\) and successive products \(-w_{i+1}/2\) on the
chain. On the other components it is half the old Gram.
Also
\[
      X_i=\frac{x_1+\cdots+x_i}{\sqrt{i(1-i/(r+1))}}
                 \le\sqrt{\frac{e}{2(1-i/(r+1))}}\quad(i\le m).
\]
The option `half=1` uses this orientation and disables label
comparison across the chain reversal. Other independent symmetries
on the remaining components are still available.

### Complementary branches

For token \(iT k\) the subspace \(L\) is generated by the first
\(i\) unit duals in the chosen orientation. Branch one has
\(\|\operatorname{proj}_L x\|^2\le k/10000\). Branch zero has
\(\|\operatorname{proj}_{L^\perp} x\|^2\le e-k/10000\).
Their union contains the whole tested sublevel. To obtain \(M\)
for the second branch, write \(S=\{i+1,\ldots,n\}\). Then
\(L^\perp\) in the tangent space is the span of the normals
in \(S\), so \(M=G_{*,S}G_S^{-1}G_{S,*}\). The matrix for
the first branch is its difference from \(G\). The
[scope audit](../../../scripts/check_compact_wall_scope.py)
requires one orientation rule and one common label cutoff throughout
any complete subdivision.

### Keeping the strict radius term at a neighbouring vertex

In the [timelike comparison](endpoints.md#choosing-a-timelike-direction-by-a-small-cone-problem)
write \(d=1-e\). At a sublevel \(E<e\) the representing vector
has negative square less than \(-d\). Hence the norm of \(F\)
on the subspace perpendicular to a future unit \(Z\) is at most
\(\sqrt{F(Z)^2-d}\). For \(0\le a<1\) we have
\[
   \sqrt{F(Z)^2-d}\ \le\frac{F(Z)-a\sqrt d}{\sqrt{1-a^2}}.
\]
Both sides are nonnegative. After clearing the denominator the
difference of squares is \((aF(Z)-\sqrt d)^2\). Choosing a dyadic
\(a\) gives another linear inequality at that vertex. This
improvement vanishes at \(e=1\).

## Pairwise meetings in the simply laced case

In the flag cases of dimensions eleven and twelve the actual
opposite on any edge is disjoint from the dropped wall. This
remains true at every other vertex. All opposites at that vertex
are distinct. In the [changed basis](endpoints.md) at a vertex
with inverse Gram \(C\), the tangent along the \(i\)th edge to
its other endpoint satisfies
\[
        t_i^2=1-\frac{1-q}{C_{ii}(\mu+\rho)^2}
                    \ge 1-\frac{1}{C_{ii}} .
\]
Here \(\mu>1\) and both \(q,\rho\) are nonnegative. Hence all
the distinct-wall step estimates and the displayed edge lower
bound are available even before the opposite is identified.
The endpoint inequality uses the actual value of \(F\) there.

The [link test](links.hpp) also checks whether two closing
walls can meet. If they meet then they and the other \(n-2\)
old walls meet pairwise, hence have positive definite Gram.
Their old contacts on this set are known exactly. Test the two
possibilities of a right angle or a simple bond separately.
Disjoint contact remains an entire interval. For this test the
angle of the two **actual** walls is used before projection.
Once all possible contacts of a pair are known, intersect their
scaled product interval with the interval hull of the possible
scaled values. In a general chamber allow all labels, with every
unexamined value from the first remaining cosine upwards.

The [simultaneous test](cliques.hpp) uses the same observation
when every pair of a set of closing walls is forced to meet.
Add the old walls on the unchanged directions and drop any
uncertain simple bonds. If even the resulting diagram is not
positive definite, the full one is impossible, by monotonicity
of the largest adjacency eigenvalue. The test of positive
definiteness uses the [tree criterion](linear_program.md#descending-two-dimensions).
Only the simply laced cases with the proved flag property use
this test.

## Three closing walls at once

Let \(d_i\) be three distinct closing normals at their actual positive
scales. Clear the same set of old incident normals from all three and
write \(m_i\) for the results. The test uses the empty set or all old
normals except one released direction for each of the three closing
walls. In either case \(s_i=-p\cdot m_i>0\), \(f_i=F(m_i)>0\).
Any positive linear combination of the \(m_i\) has nonpositive
products with all other walls by construction and acuteness. Its
product with the original \(d_i\) equals that with \(m_i\).
This last observation checks the three walls that acuteness alone
does not check.

Write \(B\) for the Gram of the \(m_i\), \(D=\det B\), and
\(L=\operatorname{adj}(B)\). We use this test only with strictly
positive diagonal entries of \(B\). Choose \(u=s\) or \(u=e_j\)
and set \(v=Lu\), \(c=u^\top v\). Use only \(v\ge0\), \(c>0\)
and, in the second case, \(v_j>0\). For \(Y=\sum v_i m_i\)
one has \(Y^2=Dc\), \(Y\cdot m_i=D u_i\). Hence
\[
                     v^\top f\ \le\ \sqrt{|D|c}.
\]
Indeed, if \(D<0\) the vector is future timelike and feasible after
normalization. At \(D=0\) it would give an ideal point. If \(D>0\)
with \(u=s\), all \(v_i\) are positive since \(Bv=Ds>0\) and the
off-diagonals are nonpositive. Scaling \(B\) by these entries on
both sides gives a strictly diagonally dominant positive definite
matrix. The feasible point \((Dp+Y)/\sqrt{D^2+Dc}\) then yields
the stronger inequality
\[
                     v^\top f\le \sqrt{D^2+Dc}-D.
\]
In the case \(u=e_j\) the complementary two by two principal minor
equals \(v_j>0\). Positive definiteness follows from this and
\(D>0\). Project \(p\) off the three cleared walls by inverse
positivity. The resulting future unit point lies in the chamber.
The functional on its tangent space has squared norm at most
\(1-(1-E)=E\), so \(v^\top f\le\sqrt{eDc}\).

The [three-wall test](triple.hpp) uses the first bound across an
uncertain determinant and a sharper one only when the positive
sign is certified. All \(f_i\) are positive, so decreasing each
coefficient on the left to its lower endpoint preserves validity.
A numerical point may select which of the valid inequalities to
append. No inequality depends on the accuracy of that point.

The optional limit on how many axes to price during an intermediate
pass retains every alternative on a skipped axis. The interval
intersection uses only the priced axes. The recursion still has to
cover every remaining direction or prove that the current branch
is empty.

## A tighter comparison after one disjoint opening

Suppose the closing wall \(a\), in unit scale, is disjoint from
the wall on direction \(i\). In the [compact parameter](coverage.md)
write \(D=C_{ii}\), \(R=G_{-i}^{-1}\beta_{-i}\), extended by zero
at \(i\), \(k=1-\beta_{-i}^\top R\), and set
\[
       \rho=y\sqrt{k/D},\qquad t=\sqrt{1-\rho^2}.
\]
The adjacent vertex is \(q=(p-tU_i)/\rho\). The elementary change of
basis gives
\[
  \rho F(q)=1-tX_i,\qquad
  \rho F(a)=\sqrt k(t-X_i)-\rho R^\top \xi.
\]
In particular \(t-X_i>0\). At \(q\) all Gram entries of the retained
old normals and their contacts with \(a\) are independent of \(y\).
For any other wall written \(w=s p-\sum v_jn_j\) one has
\(-q\cdot w=(s-t v_i/\sqrt D)/\rho\). This includes the old dropped
normal by taking \(s=0,v_i=-1\).

Use a comparison \(b F(q)-u F(a)-w^\top\xi\le r\). We may increase
\(u\) to its upper endpoint since \(F(a)>0\). Substitution gives
\[
     (bt-u\sqrt k)X_i+\rho(w-uR)^\top\xi
                       \ge b-\rho r-u\sqrt k\,t.
\]
When \(b,u\ge0\), an upper bound for \(t\) valid at any
\(0\le c<1\) is \((1-c\rho)/\sqrt{1-c^2}\), by the scalar product
of two unit vectors. This gives a second linear comparison using
a parameter \(c\) close to \(\rho\). Another form uses
\(F(q)=\rho+t(F(a)+R^\top\xi)/\sqrt k\). Let
\(l\le bt/\sqrt k\), replace this coefficient by \(l\) and use
\(F(a)+R^\top\xi=\sqrt D(t-X_i)/y\). The lower endpoint of
\((l-u)\sqrt D/y\) is valid because the gap \(t-X_i\) is
nonnegative. All three rows in the [change of basis](shift.hpp)
concern the same \(y\) as the original edge. Other external wall
products and the upper bound one on \(F\) are unchanged.

## Seeing the polygon from its projected centre

In the [angle comparison](README.md#counting-the-corners-of-a-projected-polygon)
let \(P\) be the squared projection onto the released plane,
\(z=\sqrt{1-P}\), and \(K\) the old cosine. Project the vector
representing \(F\) onto the Lorentz three-space of the polygon
and normalize it to a point \(O\). At consecutive sides with unit
outward normals, heights \(u,v\) and cosine \(c\ge0\), the angle
at \(O\) between the feet of the perpendiculars has cosine
\[
        \frac{uv-cz^2}{\sqrt{u^2+z^2}\sqrt{v^2+z^2}}.
\]
Indeed the tangent direction towards each foot is the projection
of its outward normal onto \(O^\perp\). The feet lie on their
respective sides by acuteness, so the angles sum to \(2\pi\).
The expression is maximal at \(c=0\) for fixed positive heights.
Write \(\psi_z(u,v)\) for this right-angle lower bound on the
angle. It is increasing in \(z\), decreasing in both heights and
convex in \(u\) for fixed \(v\). With \(a=v/\sqrt{z^2+v^2}\) its
derivative in \(u\) is
\[
              \frac{-a z^2}{(z^2+u^2)\sqrt{z^2+(1-a^2)u^2}} .
\]

Assume the two sides after the original ones are disjoint, with
heights at most \(h\). There are at least five corners. If \(u,v\)
are the old side heights, \(u+v\le\sqrt{2(1-K)P}\) by Cauchy
on the sum of the two unit normals. The two adjacent corners
therefore contribute at least
\(2\psi_z(\sqrt{(1-K)P/2},h)\). Each of the two next corners
uses a side of height \(f\le h\). Write \(g\) for its other side
height. Projection at this corner gives \(f^2+g^2\le P\).
Thus \(fg\le J\) where \(J=h\sqrt{P-h^2}\) for \(h^2<P/2\)
and \(J=P/2\) otherwise. The angle is at least
\(\arg(J+\mathrm{i} z)\) by the displayed cosine formula.
These two corners are distinct even in a pentagon. Including
the original corner and dividing by two gives
\[
 \arctan\!\left(z\sqrt{\frac{1+K}{1-K}}\right)
    +\psi_z(\sqrt{(1-K)P/2},h)+\arg(J+\mathrm{i}z)\le\pi .
\]
Every term increases with \(z\). The [angle test](visible.hpp)
uses the sign of the imaginary part of the product of the three
factors, with positive real and imaginary parts. A negative sign
rejects that \(z\) and all larger ones.

For a side with no retained contacts its height is that of the
actual unit wall, so the original height cap applies when available.
More generally a wall with time \(s\), projected squared length
\(\sigma\) and coefficient \(A_i\) along \(U_i\) has projected
height at most \((s-A_i X_i)/\sqrt\sigma\). Its spatial projection
is a nonnegative combination of \(U_i,U_j\) and
\(X_j\ge K X_i\). This explains the bound even when the actual
wall has other contacts. Only a certified lower bound on \(X_i\)
is used. Rounding up the resulting height cap weakens the angle
comparison.

## Interval bounds from the linear rows

The coordinate change between heights and dual directions is
\(\xi=G\,\mathrm{diag}(\sqrt{C_{ii}})X\).
For any row \(A^\top\xi\ge b\) take an upper bound \(c_i\) on each
coefficient of \(X_i\) after this change. The resulting inequality
\(c^\top X\ge b\) is necessary because the actual \(X_i\) are positive.
Keep every original row. On a box \(l\le X\le u\), set
\[
       \delta=\sum_{c_i>0} c_i u_i+\sum_{c_i<0} c_i l_i-b.
\]
If \(\delta<0\), the box is empty. Otherwise each term can drop by
at most \(\delta\) from its maximum, so \(X_i\ge u_i-\delta/c_i\)
for \(c_i>0\) and \(X_i\le l_i+\delta/|c_i|\) for \(c_i<0\).
The [implementation](heights.hpp) uses integer arithmetic, including
the divisibility rounding. It can stop at any pass. The original box
still contains every actual point after each of these intersections.
One can also test a single threshold by adding its opposite inequality
to any subset of the rows and checking the resulting integer price.
The resulting restrictions enter only in the subtree where they
were derived.

When all walls are assigned, [refinement](refinement.hpp) can repeat
the same contractions and retry the other endpoint and polygon tests
before recording an open box. The limits on these extra steps have
no mathematical effect. A box still open at the limit prevents a
complete cover.

## Checking forced affine subdiagrams

Fix two proposed closing walls and one proposed label \(2\) through \(6\)
between them. Work with these two and the incident walls at \(p\).
Every nonzero contact is an edge, including a disjoint contact. Disjoint
and large-label contacts can be used to rule out an induced shape but
are never substituted for a specified small label.

An induced subdiagram with a positive null vector is forbidden by the
[compactness argument](linear_program.md#descending-two-dimensions).
For the simple-bond test keep both extra vertices when their mutual
label is two or three, and discard every old node with a larger bond to
either. At each remaining heavy old edge try deleting either endpoint.
The resulting diagrams have only simple bonds. The tree criterion in
the same argument detects a forbidden subdiagram whenever their Gram
is not positive definite.

The [other tests](affine.hpp) use the following induced shapes. The
listed positive values solve the null equation for twice the Gram,
whose diagonal is two and whose negative off-diagonal entries have
magnitudes \(1,\sqrt2,\sqrt3\) on labels three, four, six respectively.

| Shape | Values |
|---|---|
| Path with labels six and three | \(\sqrt3,2,1\) in order |
| Path starting and ending with a double bond, with only simple bonds between | One on both ends and \(\sqrt2\) on the internal nodes |
| Path starting with a double bond, continuing by simple bonds and ending in a fork with two simple leaves | \(\sqrt2\) at the initial node, two along the stem including the fork, one on the leaves |
| Path with labels \(3,4,3,3\) | \(\sqrt2,2\sqrt2,3,2,1\) in order |

These are sufficient obstructions. No converse is used. For example
the procedure drops a proposed simple path as soon as two
nonconsecutive vertices have another contact. The
[positive control](example.hpp) includes both paths and examples
with additional contacts where these specific obstructions do not
apply. It also keeps the two actual extremal vertices of the known
eight-dimensional chamber.

## Splitting a contact before splitting a distance

For two assigned disjoint openings with different anchors, their
closing walls are distinct. The [split](split.hpp) at an integer
\(m\) puts labels at most \(m\) in one child. The other child takes
labels at least \(m+1\) and **every disjoint product**. This uses
the actual labels before any projection. Earlier bounds on the same
pair stay in force, and all bounds are restored on return to the
parent. Each child can restrict the product interval and contract
the two distances with its own list of labels. A previously cached
pair calculation is not substituted for a restricted one. The
test for selecting a split never discards a contact. Both children
must close.

## Retaining conditional bounds

When a common set of wall choices is divided again, every inequality
already proved for that set still holds on every child. The
[price routine](price.hpp) can keep the rows with nonzero multipliers
in a proposed price. It copies their original integer coefficients
unchanged. No sign from a floating point test supplies an inequality.
A sibling receives only the rows of its own ancestors.

Here is the optional second use of a spherical cap. Write \(a\) for
the old normal coefficients of a priced vector, \(r=\sqrt{a^\top Ga}\)
and suppose \(a^\top\xi\ge br\) with \(b>0\). Work on \(E<e\).
For any unit \(V\) let \(k\) be its inner product with the unit priced
vector. If \(k\ge0\), the component of \(x\) on this vector is at
least \(b\), giving
\[
        x\cdot V\ge kb-\sqrt{(1-k^2)(e-b^2)} .
\]
If \(k\le b/\sqrt e\), we also have
\[
        x\cdot V\le kb+\sqrt{(1-k^2)(e-b^2)} .
\]
Indeed \(ku+\sqrt{(1-k^2)(e-u^2)}\) is decreasing on
\(b\le u\le\sqrt e\) in the second case. Both comparisons use only
a lower bound on \(b\). They apply to either \(V=U_i\) with
\(k=a_i/(r\sqrt{C_{ii}})\), or \(V=n_i\) with
\(k=(Ga)_i/r\). Thus each price can bound all the old heights
\(\xi_i\) as well as the edge components \(X_i\). The
[conditional check](condition.hpp) takes the enclosing interval
over all alternatives for a given edge, and intersects those
intervals over different edges. There is one vector \(x\), even
when each interval was proved using a different wall.

## Comparing the two directions along one edge

Suppose the opposite \(w\) on axis \(i\) is disjoint from the
dropped wall. Project off the \(n-1\) retained incident normals as
in the [distance parameter](coverage.md). Write \(R\) for their
correction coefficients and \(K>0\) for the squared projected norm
of the unit wall. Put \(X=F(U_i)\) and write \(\ell\) for the
edge length, \(t=\tanh\ell,\ \rho=1/\cosh\ell\). At the other end
\(q\) let \(Y\) be the value of \(F\) on the unit dual for going
back and put \(H=F(q)\). The two-dimensional change of basis gives
\[
 Y=(t-X)/\rho=(F(w)+R^\top\xi)/\sqrt K,\qquad
 H=(1-tX)/\rho=\rho+tY,\qquad H^2-Y^2=1-X^2 .
\]
All the correction coefficients are nonnegative. Since \(H\le1\),
we have
\[
                R^\top\xi/\sqrt K \le Y\le X .
\]
The [opening test](wall.hpp) thus has a row independent of the
unknown distance. It retains all closing walls, including the ones
orthogonal to every retained wall where this bound is trivial.

For a comparison \(bH-vF(w)\le r+u^\top\xi\) at \(q\),
substitute \(H=\rho+tY\). The coefficient of \(Y\) becomes
\(bt-v\sqrt K\). Use a lower bound for this coefficient and
then the lower or upper bound for \(Y\) according to its sign.
There is an additional comparison for \(b>0\). For \(0\le a\le1\)
Cauchy gives
\[
 H\ \ge\ aY+\sqrt{1-a^2}\sqrt{1-X^2}.
\]
On any enclosing interval \(l\le X\le h\) in \([0,1]\), replace
the last square root by its lower chord
\[
  \sqrt{1-h^2}
       +\frac{(l+h)(h-X)}{\sqrt{1-l^2}+\sqrt{1-h^2}} .
\]
Use \(l\) from the forward edge inequality and \(h\) from \(X\le t\).
Handle the coefficient \(ba-v\sqrt K\) of \(Y\) as above.
All of these [endpoint rows](shift.hpp) act on the original vector.

## Keeping two distances in a local linear program

This optional calculation applies when both dropped walls are
disjoint from their opposites. It strengthens the price in a box
without first dividing that box along either distance.

For one edge put \(k_i=\sqrt K\) in the notation of the preceding
calculation and \(R_i=R/k_i\). Write \(c=\rho_i\) and
\(T(c)=\sqrt{1-c^2}\). Multiply the actual opposite by \(c/k_i\).
Its new length is \(c/k_i\) and it has the expression
\[
       T(c)p-U_i-c N R_i
\]
with \(N\) the matrix of the old unit normals as columns. Thus
\(Y_i=F(w_i)/k_i+R_i^\top\xi\), where \(w_i\) has unit length.
Use \(d\) for the other reciprocal cosh. The exact contact
\(g=-w_i\cdot w_j\) of the two unit walls, including any
disjoint distance, satisfies
\[
  T(c)T(d)=K_{ij}+A c+B d+Dcd,
\qquad
\begin{split}
 A&=(R_i)_j/\sqrt{C_{jj}},\quad B=(R_j)_i/\sqrt{C_{ii}},\\
 D&=R_i^\top G R_j+g/(k_i k_j).
\end{split}
\]
Here \(K_{ij}=U_i\cdot U_j\). All constraints below are necessary
for the **same** distances \(c,d\) and the same heights.

### Each individual distance

Suppose \(l\le c\le h\), set \(L=T(h), H=T(l)\), and write
\(\alpha-\beta c\) for the chord of \(T\) on this interval. Then
\(\beta=(l+h)/(L+H)\) and \(\alpha=L+\beta h\).
The forward comparison gives \(b=J(L)\le X_i\le H\).
Since \(T(c)=X_i+cY_i\) and \(0\le Y_i\le X_i\), we obtain
\[
\begin{split}
 (\beta+H)c&\ge\alpha+lH-(1+l)X_i,\\
 (\beta+b)c&\ge\alpha+hb-(1+h)X_i,\\
 (\beta+h_0/k_i)c&\ge\alpha-X_i-h R_i^\top\xi .
\end{split}
\]
In the first two lines use \(cX_i\le lX_i+H(c-l)\) and
\(cX_i\le hX_i+b(c-h)\), respectively. In the third line
\(h_0\) is any upper bound on the unit wall height. One always
suffices, since the projection of the centre onto that wall
is feasible by acuteness. For \(0<r<1\), the supporting line to
the circle gives an upper bound as well,
\[
          rc\le1-T(r)(X_i+l R_i^\top\xi).
\]

### Using their contact

The function \(T(c)T(d)\) is jointly concave on the unit square.
Its two pure second derivatives in the interior are negative and
its Hessian determinant is
\[
                  \frac{1-c^2 d^2}{(1-c^2)(1-d^2)} .
\]
For an upper bound take the tangent at the midpoint of the box.
For a lower bound take both upper or both lower endpoints \(s,t\)
of the respective ranges of \(T(c),T(d)\). Use
\(T(c)T(d)\ge t T(c)+s T(d)-st\) and replace each square root
by its chord. These tests allow endpoints on the unit square.

On the right side of the contact equation take respectively
a lower or an upper bound for \(D\). The lower bound alone
suffices on the unbounded distance interval. For the product \(cd\)
use the linear comparisons
\[
                  cd-(u d+v c-uv)=(c-u)(d-v) .
\]
Take \(u,v\) at endpoints of the respective distance intervals. Use the lower
comparison for two lower or two upper endpoints and the upper
comparison for opposite choices. Reverse the inequality for
a negative coefficient.

The [implementation](joint.hpp) now has a row \(a c+b' d\le v\)
or \(a c+b' d\ge v\). A negative coefficient can be removed using
the corresponding endpoint of the box. For each positive coefficient
substitute one of the individual lower bounds in a row with
\(\le\), or the individual upper bound in a row with \(\ge\).
This eliminates both distance variables and gives a linear inequality
in the original \(\xi\). All rows are optional when a chart is too
wide to divide safely.

The [regression](example.hpp) checks this projection separately
from the known chamber. In the old positive definite Gram it takes
two axis directions and two pure openings. Choose \(c\) first and
solve \(T(c)T(d)=K_{ij}+g\,c\,d\) for \(d>0\), using \(g\) equal
to zero, \(1/2,\sqrt{2}/2\) or the limiting value one.
Take
\(X_i=(1-\eta)T(c)\) and \(X_j=(1-\eta)T(d)\) with
\(0<\eta\le\min(c,d)/10\) and project onto their span. This
satisfies the edge inequalities, since
\(\eta\le c/(1+c),d/(1+d)\). The two heights are at most \(1/10\).
The test keeps cases with nonnegative old heights and energy
below one, widens the two distance intervals and checks the actual
integer rows against the point. These tests concern only the two selected walls. Realizability
of the data by a compact chamber is unnecessary.

## Testing a further wall from both ends

Let \(q\) be obtained from \(p\) by replacing wall \(i\). Suppose
a different edge at \(q\), indexed by \(j\), cannot end on any of
the already assigned walls. This means that for **each** such wall
the upper bound of its spatial coefficient on the direction is
strictly smaller than the lower bound of its time. Compactness
requires a further wall \(w\), distinct from all those already
tested. Its possible contacts at \(q\) are covered by the
[continuation domains](endpoints.md#checking-whether-an-edge-can-be-continued).

On a disjoint opening at \(j\), the [interval test](extension.hpp)
can intersect the whole allowed sets before dividing the distances.
To see this, use \(C_q\) for the inverse Gram at \(q\) and
\(v=C_q e_j+yR\) for the spatial coefficients of the proposed
wall of scale \(y\). Its time \(s\) satisfies
\(s^2=(C_q)_{jj}-Ky^2\) with \(K>0\). If a known exterior
wall has time \(a\), contact vector \(u\) and scale \(z\),
write \(P=(C_q u)_j\), \(L=u^\top R\).
For a contact \(g\) of the two **unit** walls,
\(a s=P+y(L+gz)\). Thus \(y\) satisfies
\[
 \bigl(a^2K+(L+gz)^2\bigr)y^2+2P(L+gz)y
       =a^2(C_q)_{jj}-P^2 .
\]
All coefficients on the left are nonnegative. At each finite
label use the closed interval around the positive root. The
remaining tail includes every disjoint contact. A lower bound
on \(g\) gives an upper bound on \(y\) for that tail, retaining
zero as an endpoint. When \(L=P=0\), positivity of the actual
times rules out \(g=0\). Take the union of the intervals for
one known exterior wall, then intersect over exterior walls.
This allows computation on a union of narrow intervals even
for the free distances. The same intersection argument holds
when quantities at \(q\) are enclosed in intervals.

The [second calculation](exterior.hpp) recovers the proposed
normal in the original coordinates. Against the old normals
other than \(i\) the contacts are unchanged. Against \(i\) use
\(a s-u^\top v\), dividing by the known scale \(z\) of old wall
\(i\) in the coordinates at \(q\). This determines the entire
old contact vector \(\beta\). With \(\sigma>0\) the proposed
scale, its original spatial coefficients and time are
\(v_p=C\beta\), \(s_p=\sqrt{\beta^\top C\beta-\sigma^2}\).
In particular the computed time must agree with
\[
    s_p=s\cosh d(p,q)-v^\top h,\qquad
    h_l=-p\cdot m_l ,
\]
where \(m_l\) are the incident unit walls at \(q\).
For each assigned exterior wall one can likewise intersect
the two expressions for its product with \(w\).
These are identities of the same actual normals.

Impose the old shadow inequalities for this one wall on all
directions at \(p\). It cannot close any of the already occupied
edges. Also impose at \(p\) its height and both projected height
comparisons with all other walls. In particular for unit walls
\(w_0,c\) with contact \(g\) one has
\[
      F(w_0)+g F(c) \le \sqrt{|1-g^2|},
      \qquad g F(w_0)+F(c) \le \sqrt{|1-g^2|}.
\]
Use the projection onto the intersection if \(g<1\), or the two
feet if \(g>1\). The scale factors are restored before rounding.
A nonpositive product with the incident walls at \(q\) is
insufficient by itself to justify any of these comparisons.
The hypothesis is that \(w\) is an actual additional wall of the
same chamber.

Finally, when the validated coordinate intervals allow it, replace
wall \(j\) at \(q\) by \(w\). This is the other end of the indicated
edge in every actual occurrence of this alternative. Test the
[vertex comparisons](endpoints.md) there as well. Every row
continues to act on the original \(\xi\). A failed calculation or
an alternative left at a resource limit leaves that edge open.


### Comparing two required continuations

For an edge with no assigned opposite keep the full collection of
surviving alternatives. An unfinished enumeration contributes no
constraint, including when a work or storage limit has been reached.
Given two completed collections, use the expression
\(s p-Nv\) of each proposed additional wall, with \(v=C\beta\)
and scale \(z\). A pair of entries can be supported in either
of two ways.

1. The walls coincide. Then \(s z'=s'z\) and
   \(\beta z'=\beta' z\), and \(s s'-\beta^\top v'=-zz'\).
2. They are distinct. Then \(s s'-\beta^\top v'\) is a product
   from the original spectrum scaled by \(zz'\). Impose again the
   two projected height comparisons when coincidence is impossible.

Test all equalities as interval inclusions. In both cases impose
the two sets of necessary inequalities on the same original vector.
The [pair test](consistency.hpp) may discard an entry only when
it has no support in a whole other collection. This is the
zero-mass implication for a common two-edge marginal. In an
actual polytope every required wall has an entry, and the two
actual entries support one another. This proves the assertion by
induction over all deletions. A truncated pass merely keeps more
entries.

### More projections with three assigned walls

In the [three-wall test](triple.hpp) one can use every set of
old walls, even when one of the three projected squared lengths
is negative. For any proposed vector of nonnegative coefficients
\(q\) in the adjugate argument, denote the projected Gram by
\(B\) and the resulting combination of normals by \(Y\).
The two alternatives are \(Bq=(\det B)e_i\) with \(q_i>0\),
and \(Bq=(\det B)s\) with \(s\) the three positive time
coefficients. With negative determinant, \(Y\) is future timelike,
has nonpositive product with each selected wall, and is a
nonnegative combination of actual normals. It therefore gives
a feasible point after normalization. With zero determinant,
a nonzero such combination is a feasible ideal vector and is
excluded. With positive determinant the Gram is automatically
positive definite, since the ambient negative index is one.
The earlier normal or point projection applies. Thus no
positive-length assumption on each individual projection is
needed when these checks on the coefficients succeed.


## A single set of domains for the next seven-dimensional test

This section specifies a larger domain for testing any target
\(3/4<e\le4/5\). It uses no higher-dimensional face estimates.
A target requires its own complete table. The
[seven-dimensional radius argument](radius.md) at \(3/4\)
uses its original, smaller table.

Fix a chamber of dimension seven and an arbitrary interior point.
At a farthest vertex write \(E\) as the sum of the orthogonal
component energies. For this reduction we need only the following
consequences of the [component argument](../compact_projection.md)
and the [small-rank estimates](../compact_native_fork.md#small-rank-inputs).
Write \(p=267/1000\), \(a=317/1000\), rounding down
\(2-\sqrt3\) and \(\sqrt3-\sqrt2\).

* A component of rank at least three costs at least \(p\).
* Two components cost at least \(p\). A singleton and a dihedral
  together cost at least \(a\).
* If two dihedrals both cost less than \(2-\sqrt3\), together
  they cost at least \(1/2\).

Assume \(E<e\). The partitions \(1^7,\ 2+1^5,\ 3+1^4\)
all cost at least \(3p>4/5\), by taking disjoint pairs and,
in the third partition, the rank three. In \(2+2+1^3\),
one dihedral of cost at least \(p\) leaves four components to
pair. Otherwise use \(1/2\) on the two dihedrals and sum the
three pair estimates on the singletons to get at least \(3p/2\)
more. In \(2+2+2+1\) choose two dihedrals either both of cost at
least \(p\) or both below \(p\). Their cost is at least \(1/2\).
The remaining pair costs at least \(a\). These five exclusions
exhaust all partitions with no rank above two or at least five
components.

In every remaining partition a dihedral costs less than
\(4/5-p\). With two dihedrals one costs less than
\((4/5-p)/2\). For a dihedral of energy less than \(b\) and old
cosine \(k\), distinct opposites require
\(k<2b/(1+b^2)\) by the two-direction comparison.
For a common opposite the larger squared tangent is at least
\(4-3/k^2\) when this is positive, by the
[one-wall estimate](radius.md#which-old-dihedral-labels-occur).
It is smaller than \(4b/(1+b)^2\). At \(b=4/5-p\) these two
alternatives exclude every label \(m\ge19\). At the smaller
threshold they exclude every label \(m\ge10\). The
[checker](../../../scripts/check_compact_radius7.py) verifies
both comparisons using
\(k\ge 1-(22/(7m))^2/2\) at the two lower endpoints. Hence
use old labels three through eighteen and with two dihedrals
require only that the smaller **label** be at most nine.
All labels on new walls remain unrestricted.

The remaining old diagrams have the following counts, with the
interchangeable factors put in order. This count uses no
purity assumption. In the actual wall test the
[small partner argument](#the-small-partner-at-the-two-higher-radius-levels)
forces a pure opposite in \(6+1\) and \(5+2\).

| Ranks | Cases | Ranks | Cases |
|---|---:|---|---:|
| \(7\) | 4 | \(4+2+1\) | 80 |
| \(6+1\) | 4 | \(4+1^3\) | 5 |
| \(5+2\) | 48 | \(3+3+1\) | 6 |
| \(5+1+1\) | 3 | \(3+2+2\) | 273 |
| \(4+3\) | 15 | \(3+2+1+1\) | 48 |

This gives 486 cases. The default additional initial row bounds the squared
component of \(x\) along each axis in a factor of rank at most four
by \(e-p\). Indeed the orthogonal complement has rank at least
three, so it contains a factor of rank at least three or two
distinct factors. The following stronger prices are optional.


### Optional bounds on whole components

For a union \(S\) of orthogonal components with a proved energy
price \(p_S\), add
\[
        \sum_{i\in S}\sqrt{C_{ii}}\xi_i\ge\sqrt{p_S},
        \qquad \|x_{S^c}\|^2\le e-p_S .
\]
Indeed \(x_S=\sum_{i\in S}\sqrt{C_{ii}}\xi_i U_i\) has
nonnegative coefficients. The triangle inequality gives the first
row and orthogonality gives the second. The latter uses the
[budget calculation](budgets.hpp) with \(M\) equal to the old
Gram on the complementary blocks and zero elsewhere.

For the enlarged seven-dimensional table one may apply the
[previous component prices](radius.md#reduction-by-orthogonal-rank)
individually and on disjoint pairs of blocks. On ranks one
through six they are \(0,.09,.298,.309,.448,.56\).
For a pair retain their sum and also take .267 on two singletons,
.317 on any other pair, .357 on \(2+2\), .44 on \(1+3\) and
.448 on \(2+3\) or on \(1+4\) with at most one further block.
In dimensions nine and ten use this operation only for the two
blocks of the [small-side reduction](coverage.md). Use .773 on
the partner of a singleton, .7321 on the partner of a dihedral,
and .09 on the dihedral.

## Eliminating a length at the next vertex

Suppose a disjoint opening at \(p\) gives the vertex \(q\).
Use the [edge comparison](#comparing-the-two-directions-along-one-edge).
After substituting for the new wall height in terms of \(Y\) and
the retained heights, a linear comparison at \(q\) has the form
\[
                    bH-aY\le r+w^\top\xi .
\]
The coefficients may be enclosed by intervals. Decrease \(b\)
and increase \(a\) to the corresponding endpoints since
\(H,Y>0\). Fix an enclosing interval of lengths and one of
forward heights \(l\le X\le h\). For \(t=\tanh\ell\),
\[
 bH-aY=\frac{(b+aX)-(bX+a)t}{\sqrt{1-t^2}}.
\]
For each fixed length this is affine in \(X\). Take its infimum
over the **same** closed length interval for every \(X\). The
resulting function \(m(X)\) is concave. Therefore, with any
lower bounds \(L\le m(l),\,M\le m(h)\), we have
\[
  \big((h-l)w+(L-M)U_i\big)^\top\xi
      \ \ge\ hL-lM-(h-l)r .
\]
Here \(U_i\) in the coefficient vector denotes its coordinates in
the old normal basis. This gives one extra row in the same local LP.

To check the two scalar minima, put \(A=b+aX,\ B=bX+a\).
The derivative in \(t\) has sign \(At-B\). Compare the values at
the interval ends and include \(\sqrt{A^2-B^2}\) whenever \(A>0\)
and \(B/A\) may be in the interval. This is the only possible
interior minimum requiring an extra value. The
[chord calculation](chord.hpp) uses an outward interval for this
test and may omit a row when the chart is poorly conditioned.
The interval for \(X\) follows from \(J(t)\le X\le t\), with an
optional intersection with the enclosure proved before adding the
new rows. This permits nonzero wall distances throughout.

### A spectral restriction on a new edge length

At any shifted vertex let \(u\) be an upper endpoint for the
dotted chart variable of an additional wall. In the notation of
[the continuation test](#testing-a-further-wall-from-both-ends),
every contact \(g\) with a distinct existing exterior wall satisfies
\[
      g u z\ \ge\ a\sqrt{(C_q)_{jj}-K u^2}-P-uL .
\]
Indeed the expression on the right decreases with \(u\) and the
one on the left increases, with equality at the actual parameter.
If the right side is greater than an upper bound for
\(\cos(\pi/m)uz\), that label and all smaller ones are excluded.
Use the first remaining lower bound for \(g\) in the same
positive-root formula. Keep the entire remaining tail. A contact
of zero is also impossible if \(L=P=0\). The
[shift calculation](shift.hpp) uses a bounded number of repetitions,
so anything left undecided still contributes to the range of possible
lengths. An already assigned exterior wall capable of closing
the edge is always an alternative in its own right.

## Keeping the individual side heights in the angle sum

Here is another direct passage from geometry to a linear row. Use the
[angle at the projected centre](#seeing-the-polygon-from-its-projected-centre).
The two sides through \(p\) and their two different successors give
four known sides. Each projected unit side height \(u\) is a positive
affine expression in the original \(\xi\), with interval coefficients
if wall distances are uncertain. The aim is to keep these expressions
in the same inequality. Write \(z=\sqrt{1-P}\) as before.

At a corner with known heights \(u,v\) let \(c\in[0,1)\) be a lower
bound for the cosine of its interior angle. For the angular separation
\(\theta\) about the projected centre we seek a row
\[
             z\theta \ge h z-a u-b v-d .                 \tag{1}
\]
The following choices can be made independently at different corners.

* With no height data use the lower bound \(2\arctan(rz)\) on
  \(\theta\), where \(r=\sqrt{(1+c)/(1-c)}\). For the actual cosine
  \(k\), write \(H\le1\) for the vertex height. The real and imaginary
  parts giving the argument are
  \(uv-kz^2\) and \(z H\sqrt{1-k^2}\). Orthogonal projection gives
  \(u^2+2kuv+v^2=(1-k^2)(H^2-z^2)\), so
  \(uv\le (1-k)(H^2-z^2)/2\). This proves the angle bound first with
  \(k,z/H\) and then with \(c,z\). Use any tangent below the
  convex function \(2z\arctan(rz)\). Its second derivative is
  \(4r/(1+r^2z^2)^2\).
* With one known height use \(\theta\ge\arctan(z/u)\), since
  \(\cos\theta\le u/\sqrt{u^2+z^2}\). A lower tangent of
  \(x\mapsto\pi/2-\arctan x\) at any \(x\ge0\), applied at
  \(u/z\) and multiplied by \(z\), gives (1).
* With both heights known, take any \(w>0\) and put
  \(q=(wu+v/w)/(2z)\). By AM–GM, \(uv\le q^2 z^2\), and
  \(\sqrt{u^2+z^2}\sqrt{v^2+z^2}\ge uv+z^2\). The cosine
  formula gives
  \[
        \theta\ge\min\{\pi/2,f(q)\},\qquad
        f(q)=2\arctan\sqrt{\frac{1+c}{1-c+2q^2}} .
  \]
  Indeed a negative numerator of the cosine already gives at least
  \(\pi/2\). Otherwise the cosine is at most \((q^2-c)/(1+q^2)\).
  Take a tangent of \(f\) at \(s\ge1\) and lower its intercept
  to \(\pi/2\) if necessary. This line is a global lower bound.
  To see it, \(-f'(s)=2s\sqrt{(1+c)/(1-c+2s^2)}/(1+s^2)\).
  The sign of \(f''\) on the positive axis is the sign of
  \(4s^4-(1-c)(1-s^2)\). The tangent is valid on the convex
  part. On the initial concave part the two endpoint comparisons
  suffice. Multiplying by \(z\) gives (1).

With only \(u\) known one can also use the last bound with \(c=0\).
The unknown \(v\) satisfies \(u^2+v^2+z^2\le1\). For any
\(u_0^2+z_0^2<1\), substitute
\[
 v\le(1-u_0u-z_0 z)/\sqrt{1-u_0^2-z_0^2}.
\]
The coefficient subtracted on \(v\) is nonnegative in that bound.

Use the three corners at \(p\) and its neighbours. If the two
successors meet they supply one further corner. If disjoint they
supply two distinct further corners, each with one known height.
If the relation is undecided take just one further corner with
no known height and \(c=0\). All omitted angles are positive.

Summing and using the angle sum \(2\pi\) gives \(Q z\le B(\xi)\)
where \(Q=\sum h-2\pi\) and \(B\) is affine. For \(Q>0\), let \(S\)
be the complementary old normals to the two released directions.
Put \(g\le1-e\) with \(g\ge0\). Then
\[
 z^2\ge g+\xi_S^\top G_S^{-1}\xi_S,\qquad
 \sqrt{g+y^\top G_S y}\,B(\xi)\ \ge\ Q(g+y^\top\xi_S)
\]
for any \(y\) by Cauchy. Use a certified positive lower endpoint
for \(Q\) before applying Cauchy, and round the square root up
since \(B\ge0\). The final inequality is a linear row.

The [calculation](radians.hpp) may use approximate values to
choose a bound or skip a comparison. For positive argument \(t\)
it bounds the arctangent with dyadic argument rounding, inversion
for \(t>1\) and the half-angle identity
\(\arctan t=2\arctan(t/(1+\sqrt{1+t^2}))\). The alternating
series through 14 and 15 terms encloses the result. It bounds
\(\pi\) by the same Machin formula as the contact table. No
floating point evaluation of an angle can reject a parameter box.

### Implementation checks

The [example control](example.hpp) also expands each measured disjoint
parameter to an interval about its true value and reapplies the endpoint
calculations. For the angle bounds it uses a separate series evaluation
without the lookup table and then tests the new rows on the original
chamber. Pairwise support is tested both directly on the distinct actual
walls, including pairing a wall with itself, and after withholding walls
from the available list.

The optional [time counters](meter.hpp) measure disjoint portions of a
run. Only the enclosing resource checks use elapsed time to stop a run,
in which case the unfinished family remains open. To avoid solving a
proposal twice, the [pricing code](price.hpp) can reuse a previous list
of multipliers when every row agrees. These are multipliers from an
unsuccessful comparison. No exclusion is inferred from reuse and the
cap calculation still evaluates all contributing rows with integers.
A short list of candidate rows may also be selected from only part of
the ordering by approximate slack. All of these choices are optional
for proving a lower bound.

## Sharing distances across the endpoint comparisons

This optional pass uses three temporary LP variables for each assigned
disjoint opening with a well conditioned chart. For axis \(i\), write
\(X=F(U_i)\), \(\ell\) for its length and \(t=\tanh\ell\). Keep
\[
    r=\operatorname{sech}\ell,\qquad H=F(q),\qquad
    Y=\frac{t-X}{r}.
\]
Here \(q\) is the other vertex. These numbers are in \([0,1]\) and
are the same in every comparison involving this edge. As in
[the two-distance calculation](#keeping-two-distances-in-a-local-linear-program)
put \(k=\sqrt{1-q_i}\) for the projected length of its unit wall,
and take \(R\) to be the vector of clearing coefficients divided by
\(k\). Thus the actual unit wall height is \(k(Y-R^\top\xi)\).
The argument uses neither independent centres nor free choices of
these three quantities.

Let \(l\le r\le u,\ L=\sqrt{1-u^2},\ U=\sqrt{1-l^2}\) and choose
any certified \(V\ge X\). The exact identities include
\[
 H=r+tY,\quad X+rY=t,\quad
 H+Y=e^\ell(1-X),\quad H-Y=e^{-\ell}(1+X).
\]
In the first equation bound \(t\) by \(L,U\). In the last two,
bound \(e^\ell\) by \((1+L)/u\) and \((1+U)/l\) when \(l>0\).
In the middle equation use the tangent and chord bounds for \(t\)
from the two-distance calculation, and
\[
 \max(lY,\ uY+Vr-uV)\le rY\le
              \min(uY,\ lY+Vr-lV).
\]
These four inequalities follow by multiplying the known nonnegative
differences on \([l,u]\times[0,V]\). Use also \(R^\top\xi\le Y\le X\),
the unit wall height cap where applicable, and the lower chords for
\(H-aY\) from [above](#eliminating-a-length-at-the-next-vertex).

Each comparison at \(q\) gives \(bH-aY\le f(\xi)\) with an affine
right-hand side. The two-wall constraints before the individual
distance substitutions link \(r_i,r_j\). For the unit walls use
the [two height comparisons](#testing-a-further-wall-from-both-ends)
in the same way, this time substituting the affine expressions in
\(Y_i,Y_j,\xi\). The system is linear. It keeps finite openings in
their original coordinates.

To eliminate the extra variables, maintain lower and upper bounds
on each, affine in \(\xi\). In a row \(\sum a_j d_j\le f(\xi)\)
round the \(a_j\) down and the right-hand side up. To bound \(d_i\),
put every other \(d_j\) at its lower bound if \(a_j>0\), at its
upper bound if \(a_j<0\). Positive \(a_i\) gives an upper bound
on \(d_i\), negative \(a_i\) a lower bound. The [linear
calculation](end_program.hpp) keeps one such bound of each kind
and can replace it by another proved bound. A proposed point only
chooses which bounds to propagate. Any lower bound cannot exceed
any upper bound on the same coordinate. This is a linear inequality
in \(\xi\) alone. Apply the original integer price check to this
inequality together with the other rows. Stopping after any number
of substitutions keeps every actual assignment. No LP optimum or
exhaustion of the substitutions is needed.

For a quick continuation test one may try the last pair of directions
that failed in another box. These indices only choose which test to
run first. The test constructs the shifted vertex anew, verifies the
absence of a known closing wall and considers **all** new closing walls
in the current box. No negative result is transferred between boxes.

## Using all the vertices forced by the same walls

Take the original \(n\) normals and the distinct walls closing their
edges. An \(n\)-subset with positive definite Gram gives an actual
vertex by [orthogonal projection](endpoints.md#the-same-linear-inequality-at-any-corner).
The old vertex is one such subset. For each other subset use the same
\(F\) and the same contact matrix. This includes vertices differing in
several walls, even when an omitted wall and an added wall do not bound
one edge from the original vertex. There is no hypothesis that every
vertex is of this form.

[The induced vertex test](induced.hpp) takes equal numbers of old
deletions and additions. It can omit any subset, for example if a pivot
is uncertain or a work limit is reached. Its unconditional rows compare
the value at such a vertex and at all known shadows with one. To go
further, take any axis for which *all* the known exterior walls have
strictly timelike projections after the other incident normals are
cleared. The wall at the other end must be distinct from every known
wall. Use the full contact domain at this vertex. Every old wall and
every other wall already assigned is either incident or exterior.
Consequently the [return to the original coordinates](#testing-a-further-wall-from-both-ends)
recovers all the necessary products also in this case.

In detail, let \(w\) be a possible new wall with positive scale \(z\),
and let \(s_p=-p\cdot w\). At any of the induced vertices let the
incident unit normals be \(m_i\), with inverse \(B^{-1}\). Write
\(q=(p+\sum\lambda_i m_i)/c\). From the vector
\(b_i=-w\cdot m_i\) recover \(v=B^{-1}b\) and use both identities
\[
       s_q=(s_p+\lambda^\top b)/c>0,\qquad
       s_q^2=b^\top v-z^2 .
\]
Check each known exterior product by \(s_q s_q'-v^\top b'\).
Dividing by the scales recovers its unit value. Impose the edge
and shadow inequalities again at \(q\), using its incident normals.
These tests can discard an alternative only if an interval comparison
or the integer price rules it out. When testing two lists of
alternatives we still allow the very same wall to serve both lists.
No truncation of a list can force an exclusion. A partial list is
dropped in its entirety.

The [chamber control](../../../scripts/check_compact_wall_example.py)
requires finding all 41 vertices of the eleven-wall example from
each of its two possible farthest vertices. It also withholds
walls and checks the additional projections directly on those
known walls. This verifies the test on a realized input. Completeness
of the domain at an arbitrary vertex follows from the contact argument,
independently of this example.

## One cone for the points obtained from known walls

Here is a way to get the basic constraints without guessing test
points. Keep \(p\) and any list of actual unit walls \(w_1,\ldots,w_m\).
Form the cone of coefficients
\[
 a_i\ge0,\qquad Y=a_0p+\sum_{i=1}^m a_iw_i,\qquad
                 Y\cdot w_i\le0\quad(1\le i\le m).
\]
Every other wall inequality holds by acuteness and feasibility of \(p\).
For nonzero coefficients \(F(Y)>0\), so \(Y\ne0\). We have \(p\cdot
Y\le0\) and \(Y^2\le0\), by taking the product with the displayed
expansion. The null case would give a feasible ideal point. Thus \(Y\)
is future timelike and
\[
                         F(Y)\le \sqrt{-Y^2}.                      \tag{*}
\]
This argument checks the omitted walls as well as the selected ones.

There are only two kinds of extreme ray to check. In the support of
an extreme ray of size \(h\), at least \(h-1\) independent wall
equalities are needed. A wall outside the support has nonpositive
products with every generator in it. Equality forces its entire row
to vanish on the support. Thus for \(a_0>0\) all supported walls are
tight. For \(a_0=0\) all but one are tight, since \(Y^2<0\). The
tight supported set \(S\) is spherical, as these walls meet in the
chamber. In the first case \(Y\) is proportional to the orthogonal
projection of \(p\) off \(S\). In the second, project the one
remaining wall off \(S\). Conversely the extreme-ray inequalities
imply (*) on the whole cone by linearity and the reverse triangle
inequality for future timelike vectors. This description concerns
points in the specified cone only.

For either choice of source \(v\), let \(B\) be the Gram on \(S\),
\(b_i=-v\cdot w_i\), \(y=B^{-1}b\) and \(t=b^\top y-v^2\).
For \(t>0\) the required comparison is linear in the original heights,
\[
                   F(v)+\sum_{i\in S}y_iF(w_i)\le\sqrt t .
\]
Indeed \(y\ge0\) and the product with a source wall is \(-t\).
If the source is a wall we may at the same time use
\[
                 (1+t)F(v)+\sum_{i\in S}y_iF(w_i)
                           \le\sqrt{t(1+t)} .
\]
The new vector is orthogonal to \(v\), has products \(-tb_i\) with
the walls of \(S\) and square \(-t(1+t)\). These two points include
the perpendicular feet when \(S\) is a single disjoint wall.

The [projection pass](cone_points.hpp) uses approximate Schur
complements to suggest supports for these linear rows. The proof of
each row recomputes the inverse by outward bordering and requires
positive pivots and \(t>0\) on the whole box. The heights are positive,
so lower endpoints of \(y\) suffice on the left. The work limit only
omits possible rows. When repeating a useful subset at a different
box, the pass finds its actual current normals and repeats the entire
interval calculation.

## Bounding a missing length before introducing a wall

At any of the forced vertices \(q\), write \(H=F(q)\),
\(Y_i=F(U_i)\), and \(t_i=\tanh\ell_i\) for the true edge length.
Two one-sided comparisons use only the already imposed linear rows.
For \(0<t<1\),
\[
 \begin{array}{ll}
 t_i\ge t &\Longrightarrow\quad H-tY_i\le\sqrt{1-t^2},\\
 t_i\le t &\Longrightarrow\quad Y_i\le tH .
 \end{array}
\]
The first tests a point on the edge. For the second, write the
closing wall as \(s q-A U_i-\sum_{j\ne i}R_jm_j\), where
\(A>0\) and the coefficients on the retained incident normals
are nonnegative by clearing. Its height is positive and \(s/A=t_i\).
An integer price contradiction after adding the first row gives an
upper bound for \(t_i\). A contradiction after adding the second
gives a lower bound. Failure to find a price gives no bound.

Suppose the bounds are \(L\le t_i\le U\). For a disjoint opening
with retained contact cost \(b<1\), the [continuation test](extension.hpp)
uses the additional interval
\[
             C_{ii}(1-U^2)\le(1-b)y^2\le C_{ii}(1-L^2)
\]
in its reciprocal parameter \(y\), with \(C\) the inverse Gram at
\(q\). Both comparisons hold for the very same length at each
occurrence. All finite openings still use the original, unprojected
labels, with the same lower and upper bounds on \(s/A\).

The [vertex order](vertex_order.hpp) may try a previously useful
subset first. It records old slots and sets of closed axes, without
carrying over any price, distance or eligibility decision. Each try
requires new witnesses for the normals, new positive pivots and a
fresh interval price. A point estimate is also allowed to stop the
optional threshold calculation early. In that event only the
unconditional shadow floor is retained. Neither shortcut eliminates
any of the possibilities in a required disjunction.

## An eight-dimensional test up to \(17/20\)

This is a domain reduction for a further radius test. The
[earlier calculation](radius.md) at \(79/100\) is independent.
Suppose \(E<e\le17/20\) at a farthest vertex in dimension eight.
Use the same component bounds as in the earlier calculation,
rounded down to
\[
  d=.090,\quad t=.298,\quad r=.309,\quad f=.448,\quad h=.560
\]
at ranks two through six, and .700 for a seven against a singleton.
Set \(p=.267\) and \(g=.317\) as in the seven-dimensional test.
Any two components cost at least \(p\), with \(g\) valid when one
has rank at least two. Two dihedrals both below \(2-\sqrt3\)
cost at least \(1/2\) together. Thus at most one dihedral has cost
below \(1/4\). If one costs less than .23 the others cost at least
\(p\), since \(.23+2-\sqrt3<1/2\).

The following nine partitions are excluded at once. For the bound
on five singletons, sum over their ten pairs and divide by four.

| Ranks | Lower bound |
|---|---|
| \(1^8\) | \(4p\) |
| \(2+1^6\) | \(d+3p\) |
| \(2+2+1^4\) | \(\min(.5,d+p)+2p\) |
| \(2+2+2+1+1\) | \(d+.5+p\) |
| \(2+2+2+2\) | \(\min(.92,d+3p)\) |
| \(3+1^5\) | \(t+5p/2\) |
| \(3+2+1^3\) | \(t+g+p\) |
| \(3+2+2+1\) | \(t+.25+g\) |
| \(3+3+1+1\) | \(2t+p\) |

There remain thirteen partitions. Use all irreducible spherical
types of each rank and the following bounds on old dihedral labels.
Here \(b\) bounds the energy of the dihedral and \(M\) is the first
excluded label. The comparison with \(1-(22/(7M))^2/2\) used above
proves both required inequalities for every \(m\ge M\).

| Ranks | \(b\) | \(M\) |
|---|---:|---:|
| \(6+2\) | \(.85-h\) | 11 |
| \(5+2+1\) | \(.85-f\) | 14 |
| \(4+2+2\), either | \(.85-r-d\) | 16 |
| \(4+2+2\), at least one | \((.85-r)/2\) | 10 |
| \(4+2+1+1\) | \(.85-r-p\) | 10 |
| \(3+3+2\) | \(.85-2t\) | 10 |

In \(4+2+2\) place the smaller label first. The small energy need
not occur at that label. Order equal ranks by type in the other
cases. The [domain checker](../../../scripts/check_compact_radius8.py)
generates 551 families. The
[small partner argument](#the-small-partner-at-the-two-higher-radius-levels)
forces a pure opposite in \(7+1\) and \(6+2\). Other partitions keep
the full contact domain. The [subspace bounds](budgets.hpp) use the listed
component and pair prices on orthogonal sums exactly as in the
seven-dimensional test.

## Three inequalities at a second vertex

Here is a local example of the comparison at a different vertex. It
also illustrates why one must check actual steps from that vertex.
Suppose that the farthest vertex \(p\) in dimension nine has a chain
of unit incident normals \(n_1,\ldots,n_7\), with \(n_8\) attached
at \(n_5\), all bonds simple, and an isolated normal \(r\).
Set \(\phi=(1+\sqrt5)/2\), \(D=\phi^2\), and write \(\omega_i\)
for the duals. The submatrix of the inverse Gram on \(1,7,8\) is
\[
 \begin{pmatrix}4&4&6\\4&8&10\\6&10&16\end{pmatrix}.
\]
Use \(U=\omega_8/4\). The following three requirements together are
impossible.

* There are two actual unit walls
  \(c=\sqrt\phi\,p-\phi\omega_1/2\) and
  \(d=\phi\sqrt\phi\,p-\phi\omega_7/2\).
* The edge in direction \(-U\) reaches a point at distance \(L\)
  with \(\cosh L\ge16\phi+9\).
* The same strict interior centre has \(p\) as a farthest vertex.

Indeed write \(F(y)=-(p-x)\cdot y\). The first row of the certificate
is \(x\cdot U\ge J=\sqrt{1-1/(8\phi+5)}\) by the edge comparison.
Put \(Y=x\cdot r\). Then \(Y<1/\phi^3\) since \(|x|<1\).
The actual opposite on the \(r\)-edge must be perpendicular to all
eight old nodes of \(E_8\). Any positive contact would have retained
cost at least \(4(1/2)^2=1\), since the least diagonal entry of the
inverse Gram is 4. Hence this wall is \(w=\kappa p-\mu r\),
where \(\kappa>0\), \(\mu=\sqrt{1+\kappa^2}\). The edge gives
\(\kappa/(1+\mu)\le Y\), whence
\(\kappa\le2Y/(1-Y^2)<1/2\). The contact
\(-w\cdot c=\kappa\sqrt\phi\) is positive and less than \(1/\sqrt2\).
It must equal \(1/2\), so \(\kappa=1/(2\sqrt\phi)\).

The three walls \(c,w,d\) form an \(H_3\) chain since
\(c\cdot d=0\) and \(-w\cdot d=\phi/2\). They are perpendicular
to the remaining \(D_6\) on \(2,3,4,5,6,8\). These nine normals
therefore give an actual vertex \(q\) by the positive definite
[projection argument](endpoints.md). Put
\[
 Z=(p+\sqrt\phi\, c+\phi\sqrt\phi\,d)/D=Dp-v,\quad
 \delta=\mu^2-\kappa^2D^2=1/(4D),\qquad
 q=(\mu Z-\kappa D r)/\sqrt\delta .
\]
Here \(Z\) has square \(-1\) and is perpendicular to \(r,c,d\).
In particular \(|v|^2=D^2-1\), \(v\cdot r=0\) and
\(m=v\cdot U=(3+5\phi)/(4\sqrt\phi)\). Positivity of \(F(c),F(d)\)
gives \(F(Z)\ge1/D\), our second row
\[
                   -v\cdot x\ge -(D-1/D)=-\sqrt5 .
\]

In \(D_6\) the five dual directions indexed by \(3,4,5,6,8\)
have correlations at least \(k=\sqrt{2/3}\) along the tree
\(34,45,56,58\). They cannot share one opposite, by the Lannér
order bound. The [two-direction comparison](endpoints.md#one-displacement-on-a-whole-component)
therefore supplies a step from \(q\) with tangent at least
\(t=\sqrt{2k/(1+k)}\) in the \(D_6\) space.
The future unit vector \((2Z-r)/\sqrt3\) is perpendicular to that
space. With \(s=\sqrt{1-t^2}=\sqrt3-\sqrt2\), this yields
\[
       F(q)\le s+t F((2Z-r)/\sqrt3).
\]
The third row is consequently
\[
       (a v+b r)\cdot x\ge aD-s,\qquad
       a=2\phi\mu-2t/\sqrt3,\qquad b=\phi^2\sqrt\phi-t/\sqrt3 .
\]
Add the three rows with weights \(10,1,1\). The right side
\(h=10J-\sqrt5+aD-s\) is positive. The [rational check](../../../scripts/check_compact_orthogonal_extension.py)
[confirms](../../../results/compact_orth2_20261223.json)
\[
         h^2>100+(a-1)^2(D^2-1)+b^2+20(a-1)m+1/4 .
\]
This contradicts \(|x|<1\) by Cauchy's inequality.

In particular, if a facet is isometric to the
[stored eight-dimensional chamber](radius.md#a-calibration-from-a-real-chamber), **no vertex in that
facet can be farthest** from a strict interior centre of the nine-dimensional
chamber. To see this, first recall the [side angle argument](../../../results/fresh_h9_h8_side_tilts_20261014.md).
If \(u_i\) is a projected unit side, the corresponding ambient wall
is \(\sin\theta_i\,u_i-\cos\theta_i\,r\) for some
\(\theta_i=\pi/m_i\). On every simple bond the two angles are
either both right or both nonright. Otherwise the ambient contact
is strictly between 0 and \(1/2\). The chain and its two branch
nodes form a connected simple-bond graph containing perpendicular
sides, so all nine are right by acuteness. Each of the two remaining
sides meets the chain at label five. For a nonright lift its ambient
contact with that neighbour would be
\(\phi\sin(\pi/m_i)/2\), strictly between \(1/2\) and \(1/\sqrt2\)
for \(m_i=3,4\), and strictly between 0 and \(1/2\) for \(m_i\ge5\).
Hence every adjoining wall is perpendicular to the facet.

Orthogonal projection of the centre gives a strict centre
in the facet. It preserves the ordering of distances to its vertices,
since their hyperbolic cosines change by a common factor. The only
possible maximizers there are its two \(E_8\) endpoints. At either
endpoint the displayed walls and edge are present, up to reversing
the chain. The conclusion concerns the location of a farthest
vertex. Excluding the facet altogether would require another argument.

## The small partner at the two higher radius levels

The following reduction applies at \(E<.8\) in dimension seven and
\(E<.85\) in dimension eight. It simplifies four of the cases in
the preceding tables. A **pure** wall of a component has zero
contact with all old nodes in every other component.

| Dimension | Ranks | Lower energy on the larger block | Closing wall on the smaller block |
|---|---|---|---|
| 7 | \(6+1\) | .61 | pure, disjoint |
| 7 | \(5+2\) | .56 | pure, shared |
| 8 | \(7+1\) | .70 | pure, disjoint |
| 8 | \(6+2\) | .61 | pure, shared |

Here and throughout the radius tests the bounds concern the
original farthest vector. To prove the table, write \(v\) for
the energy on the smaller block. The
[component estimates](radius.md#reduction-by-orthogonal-rank)
give \(v<.352\) in \(5+2\), \(v<.29\) in \(6+2\), \(v<.24\) in
\(6+1\) and \(v<.15\) in \(7+1\). In the last case the large block
already has the required price.

In all other cases, failure of the proposed price on the larger
block forces a [short wall](../compact_terminal_distances.md#a-short-wall-in-ranks-five-and-six)
on a chain \(A_r\) of rank five or six. It has a single label five
at one end, say node one, and no other contacts. Its squared time is
\[
  h=\frac{2r}{r+1}\frac{\phi^2}{4}-1,\qquad
  \phi=(1+\sqrt5)/2.
\]
For \(r=5\) it lies between .090 and .091. For \(r=6\) it lies
between .122 and .123.

Take any opposite closing an axis in the smaller block. Write \(s\)
for its unit-scale time, \(q\) for its retained cost on deleting that
axis, and \(Q\) for the part of this cost on the chain. Use
\(H(v)=4v/(1-v)^2\) and \(T(v)=4v/(1+v)^2\). The edge and shadow
comparisons give
\[
 Q<s^2\le H(v)(1-q),\qquad Q<T(v).
\]
Indeed the one possible contact on the chain contributes
\(\sqrt Q\) in the corresponding dual direction, which is at most
\(s\) times the tangent on that axis.

If \(Q>0\), the contact is simple by the bound on \(T(v)\) and the
least inverse diagonal \(2r/(r+1)\). At node \(j\) we have
\(Q=j(r+1-j)/(2(r+1))\). Its contact with the short wall is at
most \(s\sqrt h<1/2\) by \(s^2\le H(v)(1-Q)\). Hence it vanishes,
forcing
\[
          s^2=\frac1h\left(\frac{\phi(r+1-j)}{2(r+1)}\right)^2.
\]
The [rational comparisons](../../../scripts/check_compact_radius7.py)
test this expression against \(Q<s^2\le H(v)(1-Q)\). Only
\((r,j)=(5,4)\) can survive, with \(Q=2/3,\ s^2>.79\).
In this case \(q\ge Q+1/4\) is already impossible and the
closing axis has \(X_i>.52\) by
\(t_i^2=s^2/(1+s^2-q)\) and the edge comparison.

If \(Q=0\), the contact \(s\sqrt h\) is positive, so \(s^2\ge1/(4h)\).
This is impossible for \(6+1\). In the two dihedral cases
\(1/(4h)>3H(v)/4\), so \(q<1/4\). The same edge comparison gives
\(X_i>.52\) for \(r=5\) and \(X_i>.50\) for \(r=6\).

Thus no opposite can close both dihedral axes. Otherwise deleting
one of them would retain a nonzero native contact for at least one
choice of deletion, costing at least \(1/4\) in addition to \(Q\).
Distinct opposites require old label three, since label four or
larger would give \(v\ge\sqrt2-1\). The two duals therefore have
correlation \(1/2\). In rank five we get
\(3v\ge(X_1+X_2)^2>4(.52)^2>3(.352)\), and in rank six
\(3v>4(.50)^2>3(.29)\). Both are contradictions.

The larger block now has the stated price. A dihedral partner
has \(v<.24\), so its two axes share a wall by the
[low dihedral comparison](../compact_projection.md#rank-two-below-p_0).
The outside cost is at most \(3/8\), below the least positive
cost \(5/12\) on the larger block. A singleton partner has \(v<.19\).
Its [outside cost bound](radius.md#reduction-by-orthogonal-rank)
\(v(3+v)/(1+v)^2\) is less than \(3/7\), so its wall too is pure.
Unit norm then forces the disjoint contact.

The [seven](../../../scripts/check_compact_radius7.py) and
[eight](../../../scripts/check_compact_radius8.py) tables keep all
original families. They require the indicated purity in the four
two-block rows. The \(6+1+1\) case in dimension eight does not
satisfy this hypothesis.

### When two formulas for a height disagree

During the [first](../../../results/compact_cw98_failure_20261223.json)
and [instrumented](../../../results/compact_cw100_failure_20261223.json)
seven-dimensional tests, an optional calculation at an adjacent
vertex tried to intersect disjoint enclosures. One expression
projects all the known normals onto the new vertex. The other
uses the displacement along the original edge. These formulas
agree for every actual assignment. A tentative list can already
have incompatible contacts. The [corner calculation](shift.hpp)
now omits this optional vertex if the time intervals are disjoint.
This guard never removes the underlying list. The
[repeated test](../../../results/compact_cw101_20261223.json)
completed both \(D_6+A_1\) and \(E_6+A_1\). The
[new run with the small-partner reduction](../../../results/compact_cw102_20261223.json)
covered all eight connected and singleton cases in dimension seven.

## Full coverage at four fifths in dimension seven

The [scope audit](../../../results/compact_rad7scope1_20261223.json)
reconstructs all 486 cases at \(E<4/5\). Each case has one
unrestricted run covering every initial alternative on the chosen
axis. All six logs match the [same checker sources](../../../results/compact_radius7_080_source_20261223.json.gz).
The wall height, lower-dimensional face and simple-pair inputs were
disabled. The [control](../../../results/compact_cwe24_20261223.json)
preserves both strict-centre maximizers of the stored eight-dimensional
example, including the checks with two opposite walls withheld.

To replay the table audit, use these checker arguments with the
[serial watchdog](../CONSTRAINT_WORKFLOW.md). The audit checks the
saved outputs and their bindings. A complete regeneration of the
geometric comparisons also requires the archived sources and the
commands in the respective logs.

~~~sh
scripts/check_compact_radius7.py --energy 8000 \
  --archive results/compact_radius7_080_source_20261223.json.gz \
  results/compact_cw102_20261223.json results/compact_cw104_20261223.json \
  results/compact_cw105_20261223.json results/compact_cw106_20261223.json \
  results/compact_cw107_20261223.json results/compact_cw108_20261223.json
~~~

Subject to review of the geometric inputs and checker, this gives
\(\tanh^2 R\ge4/5\) for every centre in a compact Coxeter chamber
of dimension seven. The comparison extends from strict centres to
the boundary by continuity of the maximum of the finitely many
vertex distances. In particular in dimension nine the squared
normal projection onto two walls meeting with label at least
four is at most \(E-4/5\). The projected centre is feasible and
the resulting codimension-two face is Coxeter by the
[descent theorem](linear_program.md#descending-two-dimensions).
For clarity, if \(B\) is the Gram of the two normals and \(f\)
their heights, the projected future vector has squared timelike
length \(1-E+f^\top B^{-1}f\). Its maximum height on the face
is at least \(\sqrt5\) times this length and at most one.

## Full coverage at seventeen twentieths in dimension eight

The [complete table](../../../results/compact_rad8scope1_20261223.json)
contains all 551 cases in the [rank and label reduction](#an-eight-dimensional-test-up-to-1720).
The [initial run](../../../results/compact_cw103_20261223.json)
finished eight of twelve cases. It gave no conclusion for
\(D_8,A_7+A_1,D_7+A_1,E_7+A_1\). In a [fresh run](../../../results/compact_cw117_20261223.json)
these four cases close with two rounds of conditional prices and
closer subdivision of a disjoint opening. In each case the
conclusion is independent of the first attempt. The remaining
539 cases are in six batches. The [frozen checker](../../../results/compact_radius8_085_source_20261223.json.gz)
has exactly the same bytes as the one for dimension seven.
The same [positive control](../../../results/compact_cwe24_20261223.json)
applies.

To replay the coverage audit under the [watchdog](../CONSTRAINT_WORKFLOW.md)
use the following arguments.

~~~sh
scripts/check_compact_radius8.py --energy 8500 \
  --archive results/compact_radius8_085_source_20261223.json.gz \
  results/compact_cw103_20261223.json results/compact_cw110_20261223.json \
  results/compact_cw111_20261223.json results/compact_cw112_20261223.json \
  results/compact_cw113_20261223.json results/compact_cw114_20261223.json \
  results/compact_cw115_20261223.json results/compact_cw117_20261223.json
~~~

Assuming the proposed geometric comparison, we obtain
\(\tanh^2R\ge17/20\) for any centre in a compact Coxeter
eight-polytope. In dimension ten this gives the inequality
\[
                    f^\top B^{-1}f\le E-17/20
\]
for the same two-wall projection as in dimension nine.
The face is Coxeter by the [rank-two calculation](linear_program.md#descending-two-dimensions).
This is a local input to the next calculation. The earlier
ten-dimensional program is unchanged.

## A common centre for two remaining choices

Here is a direct way to compare two alternatives before selecting
either of them. On any one alternative, take the nonnegative price
of its rows in the original coordinates. After rounding its coefficients
up and its right side down, express the result as
\[
                  a\cdot x\ge h,\qquad |a|=1,\quad 0<h\le\sqrt e .
\]
The normal \(a\) is in the real old tangent space. Its squared norm
before normalization uses the Gram of the old normals, as in the
[linear certificate](linear_program.md#local-linear-certificate).
A rounded lower bound on \(h\) is sufficient. Omit the comparison
if the sign or normalization is uncertain.

For two different choices that must occur together, write
\(b\cdot x\ge k\) for the second price. Lift \(x\) to
\((x,\sqrt{e-|x|^2})\), and the two normals to vectors with last
coordinate zero. Projecting them along the lifted vector and
applying Cauchy's inequality in its orthogonal complement gives
\[
              e(a\cdot b)\ge hk-\sqrt{e-h^2}\sqrt{e-k^2}.
\]
The right side increases with both positive heights. Thus even
with outward bounds the two choices can be incompatible solely
because they require different centres. This comparison retains
the same physical distances as well. A parameter of an already
selected wall must lie in the intersection of its two allowed
interval hulls.

For any old direction vector \(m\) with \(m\cdot a\ge0\), the same
projection gives the row
\[
       m\cdot x\ge h(m\cdot a)
            -\sqrt{e-h^2}\sqrt{|m|^2-(m\cdot a)^2}.
\]
Taking the minimum right side over all choices closing one axis
gives a common linear inequality. An unavailable price leaves
this comparison unused. A suggested direction can be tested
regardless of how it was obtained.

The [pair check](mutual.hpp) removes an alternative only if some
still required axis has no compatible partner. It skips every axis
already closed by this alternative. Distinct assignments cannot
overlap in a closing axis. The contact spectrum and common
interval tests apply only to distinct walls. Induction over
removals therefore preserves every genuine choice. A limit on
the number of passes or partners simply leaves more alternatives.

### Bounding the disjoint distance with the same plane

Write \(v(y)=\omega_i+yR\) for the spatial vector in the
[reciprocal chart](coverage.md#complete-contact-domain), identifying
\(R\) with its tangent vector. Thus \(R\perp\omega_i\),
\(q=|R|^2\), and \(s(y)^2=C_{ii}-(1-q)y^2\). Before any further
positive rescaling, a bound \(H\) on the height of the unit wall gives
\[
      x\cdot v(y) \le s(y)\le x\cdot v(y)+yH .
\]
One can use \(H=\sqrt{(1-q)e}\) by clearing the retained contacts.
For a cap \(a\cdot x\ge h\) as above put
\(A=a\cdot v(y)\), \(Q=C_{ii}+qy^2\) and
\(D=\sqrt{(Q-A^2)(e-h^2)}\). Then
\[
 x\cdot v(y)\ge Ah-D\quad(A\ge0),\qquad
 x\cdot v(y)\le Ah+D\quad(A\le h\sqrt{Q/e}).
\]
For the upper bound maximize the scalar product at fixed
\(a\cdot x\), and use the displayed condition to put the unconstrained
maximizer at or below \(h\). Otherwise use \(\sqrt{eQ}\).

For each fixed actual centre the two expressions in \(x\) bracketing
\(s(y)\) are nondecreasing in \(y\) since \(R\) has nonnegative
normal coefficients. The middle term decreases. Thus failure of
the upper comparison at a test parameter excludes everything to
its left, and failure of the lower comparison excludes everything
to its right. Monotonicity of the interval estimates is unnecessary.
These tests retain one parameter for the whole wall.

The optional range cache uses the ordered pair of interval profiles
including both label endpoints, mask, anchor, disjoint flag and
distance endpoints. The cache is confined to one diagram with
fixed options and is disabled for restricted contacts or requests
requiring the individual pieces of a union.

## Three simultaneous distances

A disjoint opening has a reciprocal parameter \(y_i\) in
\([0,1]\), and
\[
 v_i=\omega_i+y_iR_i,\qquad
 s_i^2=D_i-k_i y_i^2,\quad D_i=C_{ii},\quad k_i=1-|R_i|^2.
\]
Here \(v_i\) is the spatial vector before the final constant
rescaling of the wall. For a second opening put
\(u=(R_i)_j,\ v=(R_j)_i,\ w=R_i\cdot R_j\), using normal
coefficients for the two subscripts. If \(g\) is the contact
of the two **unit** walls, the exact relation is
\[
 s_i s_j=C_{ij}+u y_i+v y_j+(w+g)y_i y_j.                 \tag{1}
\]
Neither \(w\) nor a nonright contact may be set to zero just
because both opening parameters are disjoint distances.

Hold \(y_i\) in a subinterval. For a lower or upper bound
\(g_0\ge0\) on \(g\), put \(P=C_{ij}+u y_i\) and
\(L=v+(w+g_0)y_i\). Both are nonnegative. Indeed
\(v+w y_i=R_j\cdot v_i\) is the product of nonnegative
normal coefficients with nonnegative old contact coordinates.
It follows from (1) that
\[
  (k_j s_i^2+L^2)y_j^2 + 2PLy_j
  \ \begin{cases}
       \le s_i^2D_j-P^2&\text{if }g_0\le g,\\
       \ge s_i^2D_j-P^2&\text{if }g_0\ge g .
     \end{cases}
\]
The left side is increasing on the nonnegative half-line.
Thus a lower contact bound such as acuteness gives an upper
bound for \(y_j\). A finite contact ceiling, when available,
gives a lower bound. The same argument applies to every other
opening \(y_l\) **with the same subinterval for \(y_i\)**.
Test (1) again on each resulting pair \(j,l\). If one pair
fails, discard the whole proposed subinterval of \(y_i\).
This also works with an unbounded interval of disjoint contacts.
In that case there is no upper-contact test unless the distance
box gives a finite upper bound.

The [implementation](fan.hpp) uses closed intervals throughout.
It proposes a prefix or suffix for deletion, and bisects to
improve the deleted length. It need not infer which label occurs,
or suppose failure persists beyond the tested interval.
The [control](example.hpp) includes three opening parameters
and a positive definite old Gram. It chooses the parameters
first, forms all three actual spatial vectors and calculates
the three contacts directly. The contracted intervals must keep
the chosen values. These identities also test residual vectors
different from zero and are separate from checks on realized
chambers.

## A test for an edge on the common perpendicular

Keep the [notation for two disjoint walls](README.md#a-gap-at-both-feet).
Thus \(W\) is perpendicular to both walls, and \(J\) consists of the
facet normals through both feet. Take any known subset \(S\subset J\).
Project \(p\), or any known normal with positive contact to at least
one of the two walls, onto \(W\cap S^\perp\).

**If the feet are vertices, these projected vectors have pairwise
nonnegative inner products.** Indeed in this case \(J\) is a
basis of \(W\). Projection to \(W\) preserves products with \(J\),
all nonpositive. Clearing \(S\) adds nonnegative multiples of its
normals, keeping the other products nonpositive. In the unit-normal
basis \(J\) the scalar product of any two such vectors with product
columns \(a,b\le0\) is \(a^\top G_J^{-1}b\ge0\).

Consequently a single strictly negative product proves that a
transverse direction and its negative are both available. The
[gap lemma](README.md#a-gap-at-both-feet) gives the two inequalities
\(F(q),F(q')\le\sqrt{1-t^2}\) in the original heights. No
classification of \(J\) is needed.

To compute the product for scaled walls \(c,d\), put
\(h=-c\cdot d,\ z^2=c^2,\ w^2=d^2,\ D=h^2-z^2w^2>0\).
For a source \(f\) let \(a=-f\cdot c,\ b=-f\cdot d\)
and \(v_f\) be its contacts with \(S\). For another source \(f'\)
the projected product times \(D\) equals
\[
   (w^2a+hb)a'+(ha+z^2b)b'
       +D\big(f\cdot f'-v_f^\top G_S^{-1}v_{f'}\big).
\]
The [checker](transverse.hpp) requires an upper bound strictly
below zero. It includes a regression with a unit future vector
\(p\), two orthogonal unit tangent vectors \(e_1,e_2\), and
\[
    c=-e_1,\qquad d=(3p+5e_1)/4,\qquad
    f_\pm=(2p\pm\sqrt{13}\,e_2)/3 .
\]
Here \(S\) is empty and the projections of the two last vectors are
opposite. This tests the negative sign in the formula separately
from the chamber used for the positive controls.

## A lower bound for the energy at another vertex

Let \(b\le E\) be an already proved comparison at the original
vertex. The [registration](../../../scripts/run_compact_energy_model.py)
checks this inequality using the exact lower certificate for the
same dimension in the parent model. Here is how to use it even
at a vertex which is closer than the original one.

In the [notation for another vertex](endpoints.md#the-same-linear-inequality-at-any-corner)
let \(H=F(q)\), let \(f\) be the incident heights, \(C\) the
inverse Gram of the incident normals, and \(Y_i=(Cf)_i/\sqrt{C_{ii}}\).
The Lorentz square of the original vector gives
\[
              H^2-\sum_i\sqrt{C_{ii}} f_i Y_i=1-E.
\]
We have \(Y_i\le H\). Every actual exterior normal
\(s q-\sum v_i d_i\) gives
\(Y_i\le(s\sqrt{C_{ii}}/v_i)H\) for \(v_i>0\), by positivity
of its height and inverse positivity after dropping normal \(i\).
Use any resulting upper bounds \(Y_i\le t_i H\).

Put \(c\ge\cosh d(p,q)\). Projection of \(p\) onto the incident
walls gives \(1/c\le H\le1\). Since \(f_i\ge0\),
\[
 \sum_i t_i\sqrt{C_{ii}} f_i
 \ \ge H-\frac{1-b}{H}
 \ \ge (1+c(1-b))H-(1+c)(1-b).
\]
For the last inequality multiply by \(H\) and use
\((1-H)(cH-1)\ge0\). This is linear in the original heights.
The [calculation at a vertex](shift.hpp) takes \(t_i\) from
every available exterior wall, with one as the fallback.

At \(p\) itself we can also use bounds
\(l_i\le X_i\le u_i,\ a_i\le\xi_i\le d_i\).
In the sum for \(E\), replace each product \(\xi_i X_i\) by
either upper bound
\[
             u_i \xi_i+a_i X_i-u_i a_i,\qquad
             l_i \xi_i+d_i X_i-l_i d_i.
\]
These follow from products of two nonnegative differences.
The resulting [linear form](secants.hpp) is at least \(b\).
Either choice works for every point in the current intervals.
A numerical suggestion only chooses the tighter form to try.

The optional accelerated proposal reuses an unchanged leading
Cholesky factor while choosing nonnegative prices. It may also
try a price vector of the same length from a previous problem.
Each accepted inequality is verified anew using the current
integer rows. Neither successful factorization nor a reused
price establishes an exclusion by itself.

### Projecting a conditional estimate back onto the other lengths

For an alternative closing axis \(i\), every interval for
\(X_j\) obtained under this choice also bounds the length of
the wall at \(j\). This holds in particular when that wall
has already been assigned. Apply the
[reciprocal-coordinate inequalities](coverage.md#propagating-a-price-back-to-every-wall-distance)
to each such interval, keeping the old label and distance
restrictions. Intersect the new intervals with the possible
pair contacts. Two alternatives requiring incompatible \(X_j\)
cannot occur together. For each remaining axis take the interval
hull of these lengths across all alternatives on that axis, then
intersect the hulls for different axes. If one wall occurs on
several axes, its actual length is present in all those hulls.
The [comparison](mutual.hpp) uses the conditional intervals
before a new choice is made. Omitting the optional subdivisions
on large lists of alternatives can only enlarge the intervals.

## An edge with both endpoints missing

Take any \(n-1\) known walls with positive definite Gram \(B\) and
unit normals \(m_i\). They determine an actual edge by projection.
Let \(q\) be the normalized projection of the original \(p\) onto
their line. Assume each other known wall projects to a timelike
vector on this line. Such a wall cannot cut out an endpoint. Any
unknown wall has strictly negative product with \(p\) since we
have kept all the original incident walls. Its product with the
projection numerator \(p+\sum\lambda_i m_i\) is still strictly
negative by acuteness and \(\lambda\ge0\). Hence \(q\) lies in the
interior of the edge.

Let \(f_i=F(m_i), H=F(q), T=F(U)\), where \(U\) is a choice of
unit tangent to the line at \(q\). An exterior wall \(w\) at scale
\(z>0\) has coordinates
\[
 w=sq+bU-\sum (B^{-1}a)_i m_i,\qquad
 s>|b|,\qquad a_i=-w\cdot m_i .
\]
The norm determines \(|b|\). Take one exterior wall with a proven
nonzero \(b\), choose its sign positive, and recover all the others
by taking products with it. This also gives \(T\) by applying \(F\).
Reversing direction negates all \(b\) and \(T\) at once.

In the chosen direction write the endpoint as
\(q\cosh L+U\sinh L\). The unit wall there must be
\[
 c=\sqrt{k}(q\sinh L+U\cosh L)-\sum v_i m_i,\qquad
 v=B^{-1}\beta,\qquad k=1-\beta^\top v>0 .
\]
Indeed \(q\cdot c<0\), which fixes the sign in the normal to the
endpoint. The spherical extension condition permits at most one
nonzero entry of \(\beta\) per connected component of \(B\).
We keep the full interval above the label cutoff. Failure to
recognize a bond only splits a component and allows more choices.

With \(x=\exp(-L)\) the required contact \(g=-c\cdot w/z\) satisfies
\[
 \sqrt{k}(s+b)x^2+2(gz+a^\top v)x=\sqrt{k}(s-b).
\]
The left side is increasing. Enclose its positive root separately
for each contact before intersecting the unions across the known
exterior walls. For the unbounded tail use zero as the lower
endpoint. When \(a^\top v=0,\ b<0\) the contact cannot be zero.

Suppose \(x\in[l,u]\). Put \(h\) equal to the proved unit wall
height cap when available. The useful inequalities are
\[
\begin{aligned}
 (1+u^2)H+(1-u^2)T &\le 2u,\\
 \sqrt{k}\big((1-l^2)H+(1+l^2)T\big)&\ge2l v^\top f,\\
 \sqrt{k}\big((1-u^2)H+(1+u^2)T\big)&\le2u(v^\top f+h).
\end{aligned}
\]
The first tests a point on the edge between \(q\) and the actual
endpoint. The other two use the lower and upper bounds on \(F(c)\).
Indeed \(H\sinh L+T\cosh L\) increases with \(L\) since \(H>|T|\).
Use the limiting inequality at \(l=0\).

For each direction the [edge calculation](edge_gaps.hpp) either
retains every larger value of \(u\) still possible, or omits this
direction when the work limit is reached. It needs only an upper
bound on \(x\). Having saved a surviving interval with upper endpoint
\(u\), it may ignore all later intervals with upper endpoint at most
\(u\). The first inequality at the largest retained \(u\) holds on
the entire disjunction by the same segment argument. In the absence
of a surviving interval on a completed pass the putative edge is
impossible. A time limit never supplies that conclusion.

The [control](example.hpp) takes pairs of adjacent vertices of the
stored eight-dimensional chamber and withholds both normals that
produce the endpoints. It allows \(x=1\), including the case when a
withheld wall contains \(p\). Every row on a recognized edge must
retain the given centre.

## Recovering an old contact from any other corner

Take a wall \(d\) already closing the edge at \(i\), and any
different exterior wall \(w\) proposed at a further vertex.
All quantities in this paragraph refer to the original \(p\) and
include the positive wall scales. Put \(S=[n]\setminus\{i\}\) and
let \(C_S\) denote the inverse Gram on \(S\), extended by zeros.
Write \(\alpha,\beta\) for the old contacts of \(d,w\), \(z_d,z\)
for their scales and \(s_d,s\) for their time coordinates. Use
\[
 B=\frac{(C\alpha)_i}{\sqrt{C_{ii}}},\quad
 A=\frac{(C\beta)_i}{\sqrt{C_{ii}}},\quad
 K=z_d^2-\alpha^\top C_S\alpha,\quad
 Q=\beta^\top C_S\beta-z^2 .
\]
Here \(K>0\), since \(d\) closes the edge. We must have \(Q>0\).
Otherwise \(w\) would also close the edge or give a feasible ideal
point, by the original [projection argument](coverage.md#one-lift).

Let \(P=\alpha^\top C_S\beta-d\cdot w\ge0\). After projecting
off the retained normals we have
\[
 s_d^2=B^2-K,\qquad s^2=A^2+Q,\qquad s_d s=AB+P .
\]
Squaring the last equality and cancelling \(A^2B^2\) gives
\[
 K A^2+2BP A=Q s_d^2-P^2 .
\]
The right side does not involve the old contact \(\beta_i\) if we
use the known product with \(d\) from the other vertex. On \(A\ge0\)
the left side is strictly increasing. The nonnegative solution is
the right side divided by
\(BP+\sqrt{(BP)^2+K(Qs_d^2-P^2)}\) when the denominator is positive.
Recover \(\beta_i\) linearly from \(A\), intersect with the contact
spectrum, and repeat on any other assigned edge. This is the
[exterior calculation](exterior.hpp). It may skip any uncertain
division. Its control removes walls from the chamber, recomputes
their old coordinates from the remaining contacts, and checks
inclusion of the original values.

## Using a trial price on the other coordinates

To reduce a coordinate interval, temporarily add \(X_i\ge t\) or
\(-X_i\ge t\) and ask for nonnegative integer weights as in the
[linear comparison](coverage.md#from-intervals-to-a-linear-certificate).
If the integer test succeeds we may use the opposite weak inequality.
In either case, remove the weight of the trial row. The remaining
combination is a valid price before the trial. Check it again, first
for exclusion and then for bounds on **all** the normal heights and
dual coordinates using the [spherical cap](coverage.md#propagating-a-price-back-to-every-wall-distance).
Intersect the resulting intervals. This [calculation](tilted.hpp)
can use any subset of the original rows and any finite sequence of
trial values. Even a failed price can help if the part independent
of the trial produces a useful cap.

For a shorter numerical proposal, when two rows have equal left
sides one can retain the larger right side and give the other row
zero weight. Likewise an earlier vector of nonnegative weights
can be extended by zeros if its active rows are still present.
The [integer checks](price.hpp) use the weights on the current
rows. A decision to skip a proposal gives no exclusion.

## Bounding a move within one component

At a different vertex, the shadows of the already assigned walls
give lower bounds for the length of each edge. In particular a
single shadow in a component gives a displacement in that component.
Use it whenever it is already as long as the one required in the
[component comparison](endpoints.md#one-displacement-on-a-whole-component).
Otherwise take the larger of the two guaranteed lengths. Both
arguments allow shortening the chosen displacement.

For a component with two to four axes one may need to check
whether all its edges can end on one wall. Write \(C\) for the
inverse Gram at this vertex. With the other contacts fixed, let
\(a=\mu+\rho\) for the opening at \(i\), let \(R\ge0\) be the
residual vector on deleting \(i\), and put \(k>0\) equal to one
minus its squared norm. A common wall must reach each axis \(j\)
at tangent
\[
 \frac{\sqrt{C_{ii}a^2-k}\,\sqrt{C_{jj}}}{a C_{ij}+R_j}.
\]
Where the numerator and denominator are positive this is
nondecreasing in \(a\). The sign of the derivative is the sign of
\(C_{ii}a R_j+kC_{ij}\). Once a lower bound for even one of
these lengths reaches the current comparison threshold, no larger
opening can decrease it. A disjoint opening cannot close two axes.
The [component test](shift.hpp) also has a setting which can omit
a whole comparison if the current proposal predicts little gain.
Omitting the test adds no row.

## When a further wall has to be the same wall

A compact edge is the intersection with \(n-1\) incident walls \(S\).
Suppose only one endpoint has been found in the assigned list.
Use the [continuation test](endpoints.md#checking-whether-an-edge-can-be-continued)
to get a complete list of alternatives for the other wall. Discard
the entire list if a cutoff prevents completion. Carry its data in
the original coordinates, including products with all assigned walls.

Take a proposed new wall \(w\) on some other list. Let \(z^2=w^2\),
let \(\beta_i=-w\cdot m_i\) on the unit normals of \(S\), and let
\(C\) be their inverse Gram. If
\[
                        \beta^\top C\beta\le z^2 ,
\]
then \(w\) has to be the missing wall on the first list as well.
Indeed equality is impossible for a genuine wall. Clearing \(S\)
would give a nonzero null vector satisfying all wall inequalities.
With strict inequality the extended Gram is positive definite.
The point of intersection, obtained by orthogonal projection, must
be one of the two endpoints. The known endpoint already has its full
set of \(n\) facets. The proposed wall is distinct from them all.

Thus, if this test holds in either direction, the pair must represent
the same unit normal. After correcting the scales its products with
**every** assigned normal must agree. In all other cases keep both
the equal-wall and the different-wall possibilities.

The [joint calculation](consistency.hpp) also retains the interval
hull of the edge tangents in a completed list. Use the two
[one-sided length comparisons](projections.md#bounding-a-missing-length-before-introducing-a-wall)
at its known endpoint. As with the original axes the interval hulls
of the possible centre coordinates give necessary bounds. If the
list has exactly one survivor, every row of that survivor is now a
necessary row. All these comparisons can be made before checking
whether each choice has a partner on each other list.

## Moving off a subspace spanned by known walls

The following is a form of the [gap at both feet](README.md#a-gap-at-both-feet)
for more than two walls. Let \(S\) be a set of \(k<n\) known unit
walls with positive definite Gram \(B\), inverse \(C\), and use one
additional known unit wall \(w\). Put
\[
 \beta_i=-w\cdot m_i,\qquad y=C\beta,\qquad Y=w+\sum_i y_i m_i,\qquad
 D=\beta^\top y-1 .
\]
Assume \(D>0\) and all \(y_i>0\). Then \(q=Y/\sqrt D\) is a point
of the chamber by the [positive cone test](#one-cone-for-the-points-obtained-from-known-walls).
Let \(W\) be the Euclidean space perpendicular to \(w\) and \(S\).
Its dimension is \(n-k>0\). Let \(J\) be all the walls orthogonal
to these generators. Set
\[
 h=\tfrac12\min(1,\min_i y_i),\qquad
 t=h/\sqrt{D+h^2},\qquad r=D/\sqrt{D+h^2}.
\]
For any unit \(U\in W\) with \(U\cdot e\le0\) on \(J\), we have
\[
                    F(Y)+t\sqrt D F(U)\le r .               \tag{1}
\]
Indeed \(w\) and the normals of \(S\) impose no condition on \(U\).
Any other unit wall \(f\) outside \(J\) has \(-Y\cdot f\ge h\),
by the least positive contact. Its distance to \(q\) is at least
\(\operatorname{arsinh}(h/\sqrt D)\). The point at that distance
along \(U\) therefore satisfies every wall inequality. Its height
is at most one. A smaller positive \(h\) also works.

For an available direction take the projection of \(p\), or of
a different known wall \(f\) with \(-Y\cdot f>0\), onto \(W\).
Optionally project off any known subset of \(J\) too. This adds
nonnegative multiples of those normals. In either case a nonzero
projection has the required products with \(J\). Before the optional
projection, the formula for that vector is
\[
 Z_f=f+\sum_i(Ca)_i m_i-\frac{P_f}{D}Y,\qquad
 a_i=-f\cdot m_i,\quad P_f=-f\cdot Y.
\]
If \(f\) is a unit wall and \(0<Z_f^2<1/4\), then \(Z_f\) has
zero product with every element of \(J\) by the contact spectrum.
Both directions are then available, giving \(F(Y)\le r\).
The same bound follows if any pair of the projected directions
after clearing a common subset of \(J\) has negative product.
Otherwise a full basis \(J\) would express that product by two
nonpositive columns and an entrywise nonnegative inverse Gram
matrix. Thus \(J\) does not span \(W\), and again both signs of a
transverse direction are available.

There is also a row which does not choose a direction. At least
one direction in (1) exists, by the preceding argument or by
taking a negative dual when \(J\) spans \(W\). Put \(H=F(q)\),
\(f_i=F(m_i)\) and \(c=\sqrt{1-e}\). The norm of \(F\) on \(W\)
is bounded above by \(\sqrt{H^2-f^\top C f-c^2}\) by the Lorentz
square of the original vector. For every \(a,l\) with
\(a^\top B a+l^2<1\), Cauchy gives
\[
  \sqrt{H^2-f^\top C f-c^2}
   \le\frac{H-a^\top f-lc}{\sqrt{1-a^\top B a-l^2}} .
\]
Substitute this upper bound for \(-F(U)\) on the right of
\(F(Y)\le r-t\sqrt D F(U)\). The result is linear in the
original wall heights. The [calculation](cross_sector.hpp) chooses
dyadic coefficients and verifies their norm using the original
Gram intervals. It may use a smaller nonnegative \(c\). Sampling
supports, selecting directions and stopping once enough of these
rows have been obtained leave the original disjunction intact.

## Forced simple bonds on several walls

For a set of assigned walls, mark two as compatible when their contact
is known to be either zero or one half at unit scale. This includes
any pair with contact strictly below \(\cos(\pi/4)\). Every clique
of this compatibility graph must have positive definite Gram, by the
[simply laced argument](linear_program.md#descending-two-dimensions)
applied just to those walls. In particular a clique has at most \(n\)
members. Delete any simple bonds that have yet to be proved. This
weakens the test, by monotonicity of the spectral radius for
nonnegative matrices.

The [implementation](many_links.hpp) visits maximal cliques and
checks the graph of forced bonds by the path and fork criteria.
It may skip tests, including cliques with fewer than three new
walls. Reaching the work limit gives no exclusion on unvisited
cliques. The control tests the assigned walls of the actual chamber,
a path on three additional nodes and the affine triangle.

## A gap after the projection of an exterior wall

Consider an edge at a known vertex \(q\), with unit dual \(U_i\)
pointing outwards, tangent length \(t=\tanh L\), and \(S\) the
\(n-1\) retained walls. Use the inverse \(C\) of their Gram.
Write an exterior wall of norm \(z>0\) as
\[
              w=sq-AU_i-\sum_{j\in S}(Cb)_j m_j,\qquad s>0 .
\]
Let \(\tau\) be any proved lower bound on \(t\). Suppose \(A=0\)
or \(A<s\tau\). In both cases \(A<st\), so this wall cannot close
the edge. If the actual unit wall at its far endpoint has retained
contacts \(\beta\), let \(k=1-\beta^\top C\beta>0\) and write
\(g\) for the negative of its product with \(w\). Taking that product
gives
\[
  \frac{s t-A}{\sqrt{1-t^2}}=
             \frac{g+(Cb)^\top\beta}{\sqrt k}>0.
\]
If \(g>0\), the right hand side is at least \(z/2\).
Otherwise \((Cb)_j\beta_j>0\) at some \(j\). Since
\(\beta_j\ge1/2\), we have \(k\le1-C_{jj}/4\). In particular
\(C_{jj}<4\). Thus a lower bound in all cases is
\[
   h=\min\left(\{z/2\}\cup
     \left\{\frac{(Cb)_j}{\sqrt{4-C_{jj}}}:
            (Cb)_j>0,\ C_{jj}<4\right\}\right).
\]
This improves the usual bound \(t\ge A/s\) to
\[
          t\ \ge\ \frac{sA+h\sqrt{s^2+h^2-A^2}}{s^2+h^2}.
\]
Indeed \(st-A\ge h\sqrt{1-t^2}\) and the two sides are monotone
in opposite directions. The [length calculation](jump.hpp) may
replace \(s\) by an upper bound and \(A,h\) by lower bounds.
It computes \(C\) by eliminating \(i\) from the full inverse,
taking a zero lower estimate of \(h\) when positivity is uncertain.
The improved bound on one edge may be used as \(\tau\) in
the same test on a different exterior wall. At the original vertex
the resulting length gives a lower bound on \(X_i\). At other vertices
use the [displacement inequality](endpoints.md#the-same-linear-inequality-at-any-corner)
with the original functional.

## Two gaps in a one-wall projection

Here is a uniform test for any number \(n\le12\) in the calculation.
Let \(S\) be a spherical set, with Gram \(B\), and \(w\) one other
unit wall. Write \(b_j=-w\cdot m_j\) on \(S\) and
\(K=1-b^\top B^{-1}b\). The following implications involve only
the component of \(w\). An isolated pair means that its two nodes
form that entire component.
\[
\begin{array}{ll}
 K>0&\Longrightarrow\quad K\ge 1/256\quad
           \text{or an isolated pair with label at least six},\\[2mm]
 K<0&\Longrightarrow\quad -K\ge 1/64\quad
           \text{or an isolated disjoint pair}.
\end{array}
\]
The case \(K=0\) is impossible. The nonnegative combination
\(w+\sum_j(B^{-1}b)_j m_j\) would give a nonzero null vector
satisfying every wall inequality. The original centre verifies that
the combination is nonzero and future pointing.

In the first case the extended Gram is positive definite. The
reciprocal of \(K\) is the diagonal at \(w\) of the extended inverse.
For \(A_r,B_r,D_r\) the diagonals are at most \(2r\), by the
ordinary path and fork inverses. The determinants for \(E_6,E_7,E_8\)
are \(3/64,2/128,1/256\). Those for \(F_4,H_3,H_4\) are respectively
\(1/16,3/4-a,1/2-3a/4\), where \(a=(3+\sqrt5)/8\).
In each case the complementary principal minor is at most one by
Hadamard's inequality. This proves the first assertion, including
the elementary check of pairs with label at most five.

For the second assertion, a disjoint contact already gives
\(b^\top B^{-1}b>1\). If there is a second nonzero contact its
contribution is at least \(1/4\). If the contacted node has a
neighbour in \(S\) its inverse diagonal is at least \(4/3\),
by projection onto the pair. This leaves only the stated exception.

Suppose then that all contacts are finite. Choose a minimal
nonspherical subset. It contains \(w\) and is a Lannér diagram
of order \(r=3,4,5\) by compactness. The squared norm \(K\) is
the minimum of the quadratic form with coefficient one on \(w\).
Restricting to this diagram can only increase the minimum.
If the diagram contains a cycle, a shortest one must have a bond
of label at least four since the simple cycle is affine. Its nodes
are already nonspherical, so they comprise the entire diagram.
Putting one at each node gives a value at most \(1-\sqrt2\).

For a tree let \(D\) denote the determinant. On the minimal set
the minimum is \(D/D_w\), where \(D_w\) is the determinant after
deleting \(w\), with \(0<D_w\le1\). At order three the determinant
is one minus the sum of the two squared contacts. To exceed one,
that sum is at least the lesser of \(1/4+\cos^2(\pi/7)\)
and \(1/2+a\), which exceeds \(1+1/64\).
At orders four and five all labels are at most five, since any
bond of label at least six together with a neighbouring bond is
already nonspherical. Without a five, the matching expansion of
the determinant of twice the Gram is integral. Thus
\(-D\ge 2^{-r}\).

With a five at order four, start with the proper \(H_3\) containing
that bond. Attach the fourth node as a leaf with squared contact
\(u\). Then \(D=3/4-a-u d\) for
\(d\in\{1-a,3/4,1\}\). When \(d=1-a\) negativity requires
\(u\ge1/2\), and otherwise \(u\ge1/4\) suffices for
\(-D>1/64\). At order five start with a connected four-node
subset containing the five, necessarily \(H_4\). Every three-node
principal minor of \(H_4\) is at least \(3/4-a\), so
\[
       D\le1/2-3a/4-\tfrac14(3/4-a)<-3/256 .
\]
Deleting any node leaves at least one bond of the four-node path,
so \(D_w\le3/4\). This gives \(-D/D_w\ge1/64\) in the last case too.

The [projection test](projection_gap.hpp) uses outward comparisons
with these thresholds. In a tentative spherical extension with
one contact it permits the full high-label exception. For any
finite opening at a vertex, the negative-square gap instead gives
\(s^2\ge1/64\) for a unit closing wall. Where the wall is scaled by
\(z\), the corresponding thresholds are multiplied by \(z^2\).
The isolated-pair exceptions are allowed whenever the data are
insufficient to exclude them.

A failed list can suggest which edge to try first in a later
box. Only indices are retained. The new box has its own proof
of sphericity and its own comparisons for every candidate.
The order of the edges has no mathematical significance.

## Shortening a price calculation

For a nonnegative denominator \(2^r\) the upward integer quotient is
\(-\lfloor -a/2^r\rfloor\). The [checker](price.hpp) uses this identity
with C++20 arithmetic shifts for the outward rescaling. For the
quadratic form it sums the unit diagonal and twice the off-diagonal
terms on the edges of the old diagram. All other terms are exactly
zero. The same sparse expression gives the derivative on one axis.

If a preceding approximate centre nearly satisfies all the new rows,
an optional setting can skip the search for a price. This retains the
domain and supplies no bound. When a comparison needs an enclosure,
a proposed centre, the active rows or an actual price vector, the
calculation is performed as usual.

## Continuing from a surviving endpoint

A completed list for an unfilled direction need not be the end of
the argument. In each surviving alternative add the proposed wall
to the known list and replace the released normal at the vertex
with that wall. The new vertex is the actual other endpoint for
any realization in this alternative. Every contact of the added
wall has been computed at its original scale, with intervals
containing the actual products.

At the new vertex one can use the ordinary comparisons or require
a complete list on another unfilled direction. For example, releasing
the preceding wall follows another side of the same polygon.
The [calculation](further.hpp) uses induction on a fixed maximum
number of steps. A single extension with no contradiction keeps
the preceding alternative. Reaching a work limit, omitting a
direction or failing to establish a product has the same effect.
The disjunction is rejected only after every alternative has
been excluded. The original functional and old wall list are
unchanged throughout.

## Moving perpendicular to two faces at the same time

There is a uniform version of the edge comparison that needs no
list of next vertices. Let \(D_1,D_2\) be two mutually orthogonal
spherical sets with unit normals \(m_i\). One set suffices for
the one-direction version. Denote the inverse Grams by \(C_j\)
and take positive constants
\[
               1<k_j\le \tfrac14\min_{i\in D_j}(C_j)_{ii}.
\]
For each \(j\) choose a unit dual \(V_j\) in the span of that set.
Choose \(a,b\ge0\) satisfying
\[
  a^2\le 1-1/k_1,\qquad b^2\le1-1/k_2,\qquad
  a^2+b^2\le1-1/(k_1+k_2).                         \tag{1}
\]
In the one-set case retain only the first bound with \(b=0\).

For every point \(Y\) of the common face, the point
\[
      \frac{Y-aV_1-bV_2}{\sqrt{1-a^2-b^2}}
\]
is in the chamber. Indeed the products with the defining normals
are nonpositive by duality. For any other unit wall \(w\), let
\(J\) be the indices of the sets to which it has a nonzero contact.
If \(J\) is empty the product has the same sign as at \(Y\).
Otherwise the squared length \(K\) of its orthogonal projection
onto the combined spans satisfies \(K\ge\sum_{j\in J}k_j\).
The contact columns are nonnegative with every nonzero entry at
least one half, and each inverse Gram is entrywise nonnegative.
The remaining vector is future timelike of squared norm \(1-K\),
so \(-w\cdot Y\ge\sqrt{K-1}\). Cauchy bounds the possible increase
in the product by
\(\sqrt{K\sum_{j\in J}a_j^2}\) for \(a_1=a,a_2=b\).
This is at most \(\sqrt{K-1}\) by (1). In all cases the product
is therefore nonpositive. A label-six pair also permits \(k_j=2\).
Its inverse diagonals are four, and the one case with \(0<K_j<2\)
would be a lone simple contact giving an affine three-node path.

Put \(h=\sqrt{1-a^2-b^2}\). We obtain the linear comparison
\[
       F(Y)\le h+aF(V_1)+bF(V_2).                     \tag{2}
\]
At a known vertex \(q\) in the face take \(Y=q\), or take
\(Y=(q-\tau U_i)/\sqrt{1-\tau^2}\) on any edge in the face,
using a lower bound \(\tau\) on its tangent length. Thus a
[comparison at the vertex](tube.hpp) gives
\[
     F(q)\le\tau F(U_i)+\sqrt{1-\tau^2}
                   \big(h+aF(V_1)+bF(V_2)\big).
\]
The full inverse at \(q\) restricts to the indicated inverses
because the sets used here are whole orthogonal components.

The [joint-face calculation](double_face.hpp) also projects \(p\)
or a known wall off both sets, optionally clearing the old normals
perpendicular to both. A future timelike result on normalization
is a point of the face by the positive cone comparison. Finally,
the faces used in that calculation are Coxeter. Every additional
incident normal is perpendicular to both sets, since any nonzero
contact would give \(K>1\) and a nonpositive last pivot.
Restrict the original centre to the face. The resulting timelike
length is at least \(F(V)\) for any unit vector \(V\) in the
combined span, by the orthogonal decomposition and Cauchy.
If \(e_0\) is the available squared tangent radius floor on that
face, its largest value of \(F\) is at least this timelike
length divided by \(\sqrt{1-e_0}\). Consequently
\[
       F(V)\le \sqrt{1-e_0}\,\big(h+aF(V_1)+bF(V_2)\big).
\]
The code uses individual unit duals and their normalized sum.
Only the proved lower bounds in (1) enter the comparison.
The proposed centre may suggest a direction or cause a row
to be omitted without imposing any additional condition.

A separate [order of calculation](section_corner.hpp) takes one
or two pairs with a large interior label and adds orthogonal
known walls up to rank \(n\). The computation checks a fresh
positive definite Gram for each vertex. It can use (2) and
the other vertex comparisons there, then ask for an opposite
on an edge which is still missing its other endpoint. Failing
to find a suitable vertex gives no exclusion. The control
also tries this ordering with smaller bonds, so that the same
code is exercised on the actual eight-dimensional chamber.

### Orienting equal forks

For the version with [the tie rule](symmetry.hpp), among orientations
giving the least tuple of truncated labels choose the least tuple of
opening parameters in axis order. Give finite openings the constant
one and use \(y=1/(\mu+\rho)\) for a disjoint opening. This is
well defined on the original diagram since the scaling is equivariant
under relabelling. The extra comparison requires all axes, equality of
the truncated tuples and a strict separation of the first unequal pair
of intervals. Overlap at any earlier undecided entry stops the comparison.
The rule is fixed before any regional subdivision.

## Choosing an unobstructed direction

For one or two perpendicular dihedral pairs of labels at least seven
there is an improvement of the simultaneous step. In each pair let
\(c_i\) be the cosine of its angle, let \(k_i=1/(4(1-c_i^2))\), and
write
\[
 k=\sum_i k_i,\qquad j=\min_i k_i,\qquad
 \rho=\sum_i k_i c_i/k.
\]
Choose nonnegative step lengths \(a_i\). In the case of two pairs
keep \(a_i^2\le1-1/k_i\) for each. For either number of pairs require
\[
 L=\sum_i a_i^2\le
 \min\left\{1-\frac1{k+j},\
             \frac{1-1/k+\rho}{2},\
             \frac{k-1}{\sum_i k_i c_i^2}\right\}.
\]
At any point \(Y\) on their common face there is a choice of one of
the two unit duals \(V_i\) in each pair such that
\((Y-\sum a_i V_i)/\sqrt{1-L}\) is feasible.

To see this, a wall missing contact with one or more pairs is dealt
with by the original inequalities. For the others write a unit normal
\(w=P-u\), separating the common orthogonal space from the span of
the pairs. Here \(u\) is a positive combination of duals in each pair.
Put \(K=|u|^2\). If \(K\ge k+j\), the first bound on \(L\) suffices
by Cauchy. Otherwise in each pair there is just one simple contact.
Indeed a second contact or a label at least four at least doubles
that pair's minimum contribution. Thus \(K=k\), and in each pair
the component of \(u\) is \(\sqrt{k_i}\) times one of its unit duals.

It suffices to consider walls with
\(s=-Y\cdot P<\sqrt{kL}\), since the others cannot obstruct any
choice. There is at most one such wall. For two of them, writing
\(P=sY+Z\), the two vectors \(Z\) and \(Z'\) would have squared
lengths below \(kL+1-k\), in a positive definite space.
The component products satisfy \(u\cdot u'\ge k\rho\), so
\[
   -P\cdot P'\le ss'+|Z||Z'|
     < 2kL+1-k\le k\rho\le u\cdot u'.
\]
This contradicts the nonpositive product of the two normals.
For the single possible obstruction choose the other dual in
each pair. The product with \(u\) is then
\(\sum_i a_i\sqrt{k_i}\,c_i\le\sqrt{k-1}\le s\), by the last
bound on \(L\). This proves feasibility against every wall.

The unknown choice costs only a linear upper bound. With the two
duals written \(V_{i1},V_{i2}\), both heights are bounded by
\((F(V_{i1})+F(V_{i2}))/(1+c_i)\), by nonnegativity on the two
normals. Thus a single row holds independently of which wall
might obstruct the step. The [implementation](tube.hpp) rounds
the chosen lengths down. For two eights it uses two equal lengths
exceeding \(63/100\), leaving \(\sqrt{1-L}<45/100\).

The same inequalities may use the length inferred from the complete
list for an open edge. Within a single alternative the checker can
also use that wall's shadows before taking the union of alternatives.
No direction of advance is chosen in common between two points
of the face.

The optional repeat of a missing-edge test records the old slots
of the vertex and the sets of axes closed by its new walls. The
[repeat test](induced.hpp) matches these sets again, rechecks the
vertex, verifies that the direction remains unfilled, and recalculates
the full continuation test in the new box. No previous inequality
or conclusion is transported by this ordering rule.

### A longer step for an individual dual

When the block has at least three nodes and all its inverse
diagonals exceed four, fix the chosen unit dual \(V_i\).
A contact at \(j\) implies \(K\ge K_j=C_{jj}/4\). The squared
length \(u\) of the projection transverse to \(V_i\) in this block
is bounded below by
\(u_j=(C_{jj}-C_{ij}^2/C_{ii})/4\), by the nonnegative inverse
after deleting \(i\). The possible increase of the wall product
in the numerator at distance parameter \(a\) is at most
\(a\sqrt{K-u}\). For \(u_j\ge1\) every \(a<1\) is valid against
that wall. Otherwise it suffices that
\[
            a^2\le(K_j-1)/(K_j-u_j),
\]
since the fraction increases with \(K_j\) and \(u_j\). Taking
the minimum for this dual recovers the
[individual exit bound](endpoints.md#an-exit-shared-by-a-whole-face)
at every edge shadow in the complementary face.

## Checking several remaining directions at once

After fixing some opposites, keep the disjunctions on the remaining
directions. In particular, one wall may still close several of them.
For each proposed wall retain the linear comparison and the enclosure
of the centre obtained under that choice. At most a few of the
directions with short lists need be examined. Each actual occurrence
selects a set of alternatives with disjoint closing axes that covers
these directions. Its members satisfy all the pairwise compatibility
tests, and the proposed choices must use the same centre.

For two alternatives one can intersect each distance interval with
the range permitted by the other, and impose both sets of linear
comparisons together with their mutual wall comparison. An exact
price contradiction rules out the pair. When the price proof is
unavailable the pair remains possible. The [simultaneous check](mutual.hpp)
searches for support among all choices on the selected directions.
It may omit a price, stop at a first surviving completion or retain
an entire choice if the work limit is reached. A choice is dropped
only if every trial covering the required directions has failed.
Every cut uses the original heights and energy budget.

## The total normal projection on two perpendicular pairs

Let the two pairs and \(L\) be as in the
[unobstructed step](#choosing-an-unobstructed-direction).
Suppose the \((n-4)\)-dimensional face has a proved squared tangent
radius floor \(b\), and write \(d=\sqrt{1-b}\). Let \(v\) be the
norm of the projection of the original centre vector \(p-x\)
onto the four-dimensional normal space. Write \(H\) for the
maximum of \(F\) on this face. Projection of the centre is feasible
by inverse positivity. Its timelike length is
\(\sqrt{1-E+v^2}\). Restricting \(F\) therefore gives
\(v\le dH\). Using the simultaneous displacement at a maximizing point
and Cauchy on its actual unit duals gives
\(H\le\sqrt{1-L}+\sqrt L\,v\). It follows that
\[
           v\le \min\left(d,\frac{d\sqrt{1-L}}{1-d\sqrt L}\right).
\]
The [joint face test](double_face.hpp) uses any nonnegative combination
of one unit dual per pair, divided by the Euclidean length of the two
coefficients. The comparison also works when the maximizing point on the
face is unknown. It applies only with a floor established in the indicated
dimension. A numerical substitution in the control tests the arithmetic
of the formula alone.

## A six-dimensional comparison

The [six-dimensional domain generator](../../../scripts/check_compact_radius6.py)
applies on the sublevel \(E<e\le715/1000\). Use \(267/1000\)
for any [pair of components](../compact_projection.md#inequalities-on-different-components),
and also for a [component of rank four](../compact_projection.md#ranks-three-and-four).
Six singletons cost at least three times this amount. For any old
dihedral component the other four nodes include a pair of components
or form one component of rank four. Thus the dihedral costs less
than \(b=448/1000\). For
\(c=1-\tfrac12(22/(7\cdot16))^2\) one checks
\[
           c>2b/(1+b^2),\qquad 4-3/c^2>4b/(1+b)^2.
\]
This excludes old labels at least sixteen. The first comparison
uses the different-wall bound. For a common wall, one node has
a nonzero contact. Release the other node, retaining that contact.
The edge squared tangent is at least \(4-3/\cos^2(\pi/m)\) for
these labels, by the [exit comparison](endpoints.md#a-uniform-estimate-on-the-unbounded-dihedral-labels).

All remaining partitions and irreducible spherical components are used.
In a product the token \(I_m\) has rank two, including when it is the
first component. The audit reads back the incident bonds on every
case. Dihedrals are sorted by their integer labels. No other contact
or common opposite is prescribed. In particular the label bound above
concerns only the old dihedrals. The full unbounded range on every
additional wall is retained. The 684 cases include the triples of
dihedrals, the two pairs beside two singletons, and the pair beside
four singletons. No higher-dimensional wall height, radius below the
face or prior energy floor enters the check. Each tested threshold
requires a complete audit with no unresolved case.

### Full coverage at 143 over 200

The [audit of all 684 cases](../../../results/compact_rad6scope1_20261223.json)
gives the proposed lower bound \(E\ge143/200\) in dimension six.
Across nine runs it records 22,368 nodes and 72 further interval boxes.
The [example run](../../../results/compact_cwe31_20261223.json)
checks the same version on both strict farthest vertices of the
eight-dimensional chamber. The example does not establish the floor.

In dimension ten the intersection of two mutually perpendicular
dihedral pairs with labels at least seven is a compact
six-dimensional Coxeter face, as proved above. The estimate on
this face bounds the projection of the centre onto the span of
all four normals at once. For example, for two eights one may
take \(a_1=a_2=6343/10000\) in the
[simultaneous step](#choosing-an-unobstructed-direction).
The resulting normal projection has norm below \(453/1000\).

To repeat the coverage audit use the following arguments with the
serial scientific watchdog.

~~~sh
scripts/check_compact_radius6.py --energy 7150 \
  --archive results/compact_walls25coherent_source_20261223.json.gz \
  results/compact_cw{151..159}_20261223.json
~~~

For a geometric replay, restore the files from the
[source snapshot](../../../results/compact_walls25coherent_source_20261223.json.gz)
in a separate copy and use each record's command under the same
watchdog. Check the recorded input hashes first. The audit compares
the lists of cases, incident bonds and outcomes against the expected
domain. It does not rerun the individual inequalities. The proof
and its implementation await independent review.

## One edge length at each known vertex

For a vertex \(q\) formed by the known walls, fix a direction \(i\)
without a known endpoint. Use \(C\) for the inverse incident Gram here,
\(S\) for the other directions and \(D=C_{SS}-C_{Si}C_{iS}/C_{ii}\).
An actual wall at the other endpoint has a contact column
\(\mu e_i+b\) in unit scale, with \(b_i=0\).
The interval of lengths for any such column depends on the diagram
at \(q\) alone. Write
\[
 k=1-b^\top Db,\qquad \rho=C_{iS}b_S/C_{ii},\qquad
 A=\sqrt{C_{ii}}(\mu+\rho).
\]
Deleting \(i\) gives a spherical diagram, so \(k>0\). The nonzero
entries of \(b\) are at least \(1/2\). The inverse \(D\) is
nonnegative with diagonal entries at least one. Hence there are at
most three such entries. Two cannot have \(D_{jh}>0\), since
they would attach to the same component and create a cycle.
These are complete restrictions for the purpose of forming a
superset of possibilities.

For a finite opening use every label through the cutoff and a single
closed interval up to one for the remaining labels. Treat \(b\) in
the same way. The time and tangent are
\[
                     s=\sqrt{A^2-k},\qquad t=s/A.
\]
Every already known exterior wall \(w=s_w q-\sum v_j m_j\)
of scale \(z\) must obey the contact condition on
\(s s_w-\mu v_i-b^\top v\) with scale \(z\), unless \(w\)
itself closes this direction. The latter possibility is included
separately at tangent \(s_w\sqrt{C_{ii}}/v_i\).
For a disjoint opening put \(y=1/(\mu+\rho)\).
The tangent decreases with \(y\), and each distinct exterior wall
requires a common value of \(y\) satisfying
\[
 s_w\sqrt{C_{ii}-ky^2}
   = v_i+y\big(b^\top v-\rho v_i+zg\big).
\]
Here \(g\) runs over the entire contact spectrum. The coefficient
\(b^\top v-\rho v_i\) is nonnegative by the deletion formula.
The required contact is nonincreasing in \(y\) when nonnegative.
Indeed, after division by \(y\) the numerator
\(s_w\sqrt{C_{ii}-ky^2}-v_i\) is positive and decreasing
on the interior of the feasible range, with zero also allowed at
an endpoint. Rounding a lower bound on \(g\) up to the first
compatible label gives the quadratic upper bound on \(y\)
from the [wall comparison](coverage.md). Iterating on other
walls retains the true length.

The [length calculation](steps.hpp) takes a minimum over all
surviving alternatives. A proved lower bound \(t_0\) gives the
ordinary comparison \(F(q)-t_0F(U_i)\le\sqrt{1-t_0^2}\).
This holds regardless of whether \(q\) maximizes \(F\).
The stored table contains the dependence on \(C,i\) only, with
the dimension and angle cutoff fixed. The full key is checked before
reuse. All exterior comparisons are made anew. A work limit or a
decision to omit the test leaves the previous shadow bound intact.
The example test deletes the closing wall in each of the 328
directed edges of the compact eight-dimensional chamber and compares
the result with the actual length.

## One component calculation for higher radius thresholds

For a higher test in dimension \(6,7,8\), keep *all* contacts on
the small factors, including those with other factors. No assumption
on the opposite of a small factor is needed for this domain.
Fix a target \(e\le.94\) above the respective floor already checked.
In thousandths the [individual estimates](radius.md#reduction-by-orthogonal-rank)
on ranks two through six are \(90,298,309,448,560\).
No price on higher ranks is needed to remove any case here. For
a dihedral of label \(m\) set \(c=1-(22/(7m))^2/2\).
We can increase its price to \(1000b\) whenever
\[
       c>2b/(1+b^2),\qquad 4-3/c^2>4b/(1+b)^2 .
\]
These are the two tests on different and shared walls from the
[six-dimensional comparison](#a-six-dimensional-comparison).
For \(m=32\) they hold with \(b=.673\). The other components
have total rank at least four, and hence cost at least \(267\)
together. Both left-hand sides are increasing with \(m\).
Thus only labels through 31 are needed on the old dihedrals.

With two [low dihedral components](../compact_projection.md#two-low-rank-two-components),
each below \(2-\sqrt3\), their total is above \(1/2\).
Consequently at most one dihedral costs less than \(250\) in
thousandths. If the least costs less than \(230\), every other
one costs at least \(267\) since \(230+268<500\). If it costs
at least \(230\), every other one costs at least \(250\).
Try each possible choice of the least, independently of the label
order, and take the weaker of these two bounds.

For each assignment use the following small linear certificate.
Add individual inequalities and disjoint pair inequalities on any
subset. On a set of \(h\ge2\) components also add all its pair
inequalities and divide by \(h-1\). The right side of a pair
inequality is \(267\) on two singletons and \(317\) otherwise.
Each component then occurs with total coefficient one.
The [table generator](../../../scripts/check_compact_radius_upper.py)
takes the largest of these lower bounds before minimizing over the
possible least dihedrals. Integer rounding is always downwards.
Only if the resulting total reaches \(1000e\) can the partition with
those labels be omitted. All remaining spherical component types
are tested in order. The same argument works if an individual
price is weakened. A threshold requires an audit of its entire table
before it enters any higher-dimensional calculation.

## A maximum on the facet of greatest height

There is a way to improve a bound for *all* wall heights with a
calculation in one less dimension. Keep the original functional
\(F\) with maximum one. Choose a unit wall \(d\) with greatest
\(F(d)\) and suppose \(F(d)\ge b\), with
\[
                  \frac1{\sqrt8}< b\le \frac{11}{20}.
\]
Take a vertex \(q\) maximizing \(F\) on this facet and put
\[
 H=F(q),\quad F'=F/H,\quad a=F'(d),\quad
 F'(Y)=-(q-y)\cdot Y .
\]
Thus \(H\le1,\ a\ge b,\ |y|<1\). Every unit wall \(w\)
has \(0<F'(w)\le a\). Every point of the facet satisfies
\(F'(Y)\le1\). Everywhere in the chamber we still have
\(bF'(Y)\le a\). No assertion about the angles of the facet is needed.

### A half-edge estimate using both maxima

Write \(X_i=F'(U_i)\) for the unit duals at \(q\) and \(t_i\) for
the edge tangents. For \(i\ne d\) we have \(X_i\ge J(t_i)>t_i/2\)
since the whole edge lies in the marked facet. For the remaining
axis \(X=X_d\ge a\) by the nonnegative inverse. If \(2X\le t_d\),
the point of tangent \(2X\) on this edge is feasible. Therefore
\[
 b\frac{1-2X^2}{\sqrt{1-4X^2}}\ \le\ a\ \le\ X .
\]
After squaring this implies \(b^2\le1/8\), since
\((1-2X^2)^2-8X^2(1-4X^2)=(1-6X^2)^2\). This proves
\(X_i>t_i/2\) on every axis. It does not assert the ordinary
farthest comparison on the last axis.

For a wall \(w=sq-v\) of unit length, closing axis \(i\) in block
\(D\), the contribution \(y\cdot v_D\) is at least
\(X_i(v\cdot U_i)>s/2\) by deletion and inverse positivity.
Hence the wall cannot close axes in different blocks.
A contact on any other block has spatial part \(lU_j\), since the
replacement is spherical, and gives a shadow of tangent \(l/s\).
The half-edge estimate gives \(lX_j>l^2/(2s)\). Adding, with
\(y\cdot v<s\), shows that the total squared cost outside \(D\)
is less than \(s^2\), and \(|v_D|^2>1\).

### Which diagrams to test

For an unmarked component all the one-axis and two-axis points
in that component stay in the marked facet. For a pair of
unmarked components this holds for their joint displacements too.
Thus the [unmarked prices](simple_pair.md#moving-the-maximum-to-the-ridge)
apply using the half-edge estimate just proved. Use \(267/1000\)
on any two such components, the same on one of rank at least
three and \(414/1000\) from rank five onwards.
On an unmarked dihedral use \(90/1000\) and the
[old-label test](#a-six-dimensional-comparison).
Indeed if the opposites differ, the price is at least \(J(1/2)\).
For a shared opposite the above native norm exceeds one. The
[low-dihedral list](../compact_projection.md#rank-two-below-p_0)
uses the native norm, the two exit tangents and the spherical
replacement. Its smallest price is above .09. The comparison for
[two low dihedrals](../compact_projection.md#two-low-rank-two-components)
only uses those data, their mutual contact and displacements on the
unmarked axes. We may therefore charge all but a least dihedral
\(267\) in thousandths if the least costs less than \(230\), and
\(250\) otherwise.

For the marked component of rank \(r\) use \(C_{dd} b^2\), by
positivity. The inverse diagonal satisfies \(C_{dd}\ge2r/(r+1)\).
Indeed eliminating the branches of sizes \(s_j\) at this node
subtracts from its unit pivot at least \(\sum_j s_j/(2(s_j+1))\)
by induction. This sum is at least \((r-1)/(2r)\).
The [domain calculation](../../../scripts/check_compact_marked_scope.py)
also uses the branch formula directly, rounding the squared
cosine at label five down to \(6545/10000\).

The marked wall has only right or simple contacts among walls
meeting it. A larger label would give a Coxeter ridge and
\[
             F(d)^2\le(1-\cos^2(\pi/m))(1-4/5)\le1/10,
\]
using the weaker of the two radius estimates in seven and eight
dimensions. Hence only unmarked dihedrals can have unbounded old
labels. A label at least 46 has cost at least .787. If the other
unmarked blocks are empty or consist of one singleton, \(r\ge6\).
If they consist of one other dihedral, \(r\ge5\) and its cost is
at least .09. In every other case the remaining unmarked blocks
cost at least .267 together. Each sum reaches one even at \(b=.354\).
The code checks these comparisons with rational bounds and uses
only \(b\ge.354\).

Order the blocks by decreasing rank and then by type and integer
label. One copy of each marked block type suffices in the presence
of repeats. Inside that block root the labelled tree at the mark.
Equality of the sorted lists of labelled branches, recursively,
is exactly rooted isomorphism. Keep one root in each such class.

### Checking an edge in this facet

The [calculation](facet.hpp) uses the full incident Gram of the
ambient chamber at \(q\). It can request all closing walls or just
those on the unmarked directions. In the latter case a wall may
still close the marked direction as well. If a selected wall has
a finite contact with the mark, it is right or simple as proved
above. The original contact intervals and disjoint charts apply
unchanged. The inequalities for a known wall \(w=sq-v\) of scale
\(z\) include
\[
  0\le s-y\cdot v\le z a .
\]
On another pair with a multiple bond use the ordinary projection
bound multiplied by \(a/b\), since \(1/H\le a/b\).
For a direction in the facet use the usual shadow comparison.
On the marked axis a lower bound \(t\) on the tangent gives
\(b(1-tX_d)\le a\sqrt{1-t^2}\) and \(X_d\ge t/2\).

In a projection comparison clear only sets containing the mark.
The resulting points lie on its facet by construction. For a
spacelike projected normal \(u\) the further bound
\(F'(u)^2/u^2+a^2\le1\) follows by projecting the centre onto
the subspace perpendicular to the mark, the other cleared normals
and this wall. Its normalized projection is in the facet by
inverse positivity. Its value under \(F'\) is the length of
that timelike projection and is at most one. The two linear
bounds used are \(F'(u)/|u|\le\sqrt{1-b^2}\) and
\(F'(u)/|u|+a\le\sqrt2\).
The same distinction between the two upper bounds for \(F'\)
is used at any further vertex retaining the mark. All rows
remain linear in the original normal heights at \(q\).

The control at each actual maximum of the eight-dimensional
example uses a directly checked \(X_d>1/2\) and an upper bound
on the measured ratio of the greatest height to the chosen old
wall height. These replace the corresponding hypotheses for
the comparison test only. No value of the new height bound is
assumed on this chamber. A numerical height may enter the
dimension calculation only after the matching complete facet
audit.

## Two edges with perpendicular closing walls

Here perpendicularity refers to each closing wall and the old
normals retained on its own edge. The two closing walls can meet
at any angle or be disjoint. Use their unit scale and suppose that
the two axes \(i,j\) have distinct closing walls \(w,w'\) with no
transverse part. Put \(K=U_i\cdot U_j\). Write
\[
 w=\frac{\cos A\,p-U_i}{\sin A},\quad
 w'=\frac{\cos B\,p-U_j}{\sin B},\qquad 0<A,B<\pi/2.
\]
The sines are the reciprocal edge coshes. For \(g=-w\cdot w'\),
\(f=F(w)\) and \(f'=F(w')\) the following identities hold.
\[
 \cos A\cos B-g\sin A\sin B=K,\qquad
 X_i=\cos A-f\sin A,\quad X_j=\cos B-f'\sin B .
\]
The [angle comparison](rotation.hpp) uses intervals for the two
sines and the contact. Split the contact into the right, simple,
multiple and disjoint cases, retaining overlaps. A lower bound \(l\)
for \(g\) gives an upper bound for each sine by inserting the least
value of the other sine. For instance if \(\sin B\ge t\), then
\[
  (1-t^2+l^2t^2)\sin^2 A+2Klt\sin A\le 1-t^2-K^2 .
\]
Use the lower bound on \(K\) throughout. Also
\[
         \cos(A+B)\ \ge\ K+(l-1)\sin A\sin B .
\]
On the right use the lower product if \(l\ge1\) and the upper one
otherwise. This clips the rectangle for \(A,B\) by one line. It is
safe to extend the rectangle down to zero after computing that line.

The height bounds have the form \(f,f'\le h,\ f+f'\le H\).
Use the uniform height bound in every case. For a meeting pair,
projection onto the two normals gives
\(f+f'\le\sqrt{2(1-g)}\), with the established simple and multiple
bond improvements when available. For \(g>1\) the two points
\[
 \frac{w+gw'}{\sqrt{g^2-1}},\qquad
 \frac{gw+w'}{\sqrt{g^2-1}}
\]
are feasible. Each has nonpositive product with the two chosen
normals and with every other wall. Their heights are at most one.
This gives \(f,f'\le\sqrt{1-1/g^2}\) and
\(f+f'\le2\sqrt{(g-1)/(g+1)}\). Split the disjoint range at
the successive values where the latter bound reaches one quarter,
one half and three quarters of twice the uniform height cap. The
last interval extends to infinity and uses only the uniform cap
for these two inequalities.

Fix nonnegative weights on \(X_i,X_j\). At fixed \(f,f'\), their
weighted sum decreases in both angles and is concave on the
rectangle when each displayed cosine minus height times sine is
nonnegative there. This last condition is tested with the largest
allowed heights and sines before using the comparison. Thus it is
enough to take the two ends of the maximal segment of the clipped
rectangle, or just its upper corner if that survives. The endpoints
use only square roots and the difference formula for sine. At each
end allocate \(H\) to the two heights with priority to the larger
weighted sine, respecting the cap \(h\). The least resulting price
over both ends and all contact ranges is a linear row. The last
unbounded interval may use the same lower contact as any larger
one. No upper cutoff on disjoint distances is assumed.

### Additional comparisons at the facet maximum

In the [marked calculation](facet.hpp) the proof of the
[single-wall estimate](../compact_marked_wall.md) bounds
\(a=F(d)/H\) itself by \(11/20\). Thus every unit wall has
\(F'\)-height at most \(11/20\), because the mark was chosen of
greatest height. For a simple bond we may also apply the
[two-wall estimate](simple_pair.md) in the original normalization,
then multiply by \(a/b\). On two unmarked axes the entire polygon
stays in the facet. This permits the one-wall, angle sum, projection
and complementary energy tests on their plane. The perpendicular
closing walls in the sine comparison are then perpendicular to the
mark. Both feet above, or the point obtained by projecting the
centre to the two walls and the mark, belong to the facet. The
sine comparison uses only the basic two-wall projection bound in
this normalization.

For a disjoint opening on an unmarked axis use the original
[reciprocal parameter](coverage.md) \(y\) before rescaling. With
\(D=C_{ii}\), \(k=1-q_i\), and \(R\) the retained inverse times
the contact column, we have
\[
 \sqrt{D-k y^2}=\sqrt D\,X_i+y(R^\top \xi+F'(w)).
\]
The expression in parentheses is at most \(\sqrt{k(1-b^2)}\).
Indeed clearing all old normals except \(i\) leaves a vector of
square \(k\) perpendicular to the mark. The centre projection
used above bounds the squared contribution of these two normals by
one. The same parenthesis is also bounded using interval upper
bounds on the individual old heights and on \(F'(w)\le a\).
Inserting these upper bounds gives a lower bound on \(y\) by the
same quadratic formula. In the shadow test the upper coordinate
of the marked direction is replaced by one, so no ordinary
farthest comparison on that direction is used. The common support
test uses only the planes and intervals just obtained and the
original wall contacts. Its optional price for a full chamber
maximum is disabled.

## The five-dimensional input

The [radius calculation](../../../scripts/check_compact_radius_upper.py)
also works in dimension five. For a rank-two component the other
three nodes either form one component of rank three or include
two components. They cost at least \(267/1000\) together. Hence
the cutoff at label \(32\) and the disjoint pair sums above remain
valid. Every surviving case includes all directions and any allowed
cross-contacts. There is no height bound, pure closing wall or
smaller radius assumption in this calculation.

The dimension-five bound applies to a compact Coxeter face, including
a face cut by an incident \(D_4\). The latter is Coxeter by the
finite-extension criterion. More directly, every connected spherical
extension of this branch has type \(D\) or \(E\). At a dihedral angle
in the face, each attached extra node has a single simple bond at a
leaf and gives a projected normal of squared length \(1/2\). Nonzero
angles involving one such attachment and an extra simple bond have
projected cosine \(1/\sqrt2\). Two attachments use distinct leaves
and no bond between the extra nodes. The inverse entry between two
leaves is one, so the projected cosine is \(1/2\). The disconnected
case preserves the angle or gives a right angle. No incidence or
label is prescribed on any other part of the face.

For the marked-facet distance control, if the only disjoint opening
is the mark itself, take a different mark for the interval calculation
alone. The example supplies the old heights and a measured upper
bound for every known closing wall. The test conceals the disjoint
parameter and requires the new interval to contain its actual value.

### Arithmetic checks

Division of dyadic endpoints may use a floating proposal for the
integer part. A signed integer remainder certifies the floor. If
neither the proposal nor its predecessor has a remainder in
\([0,b)\) for the positive divisor \(b\), the quotient is recomputed
by integer division. The remaining endpoint is obtained by negating
a floor. The finite cosine cache checks the entire label before
returning an entry. [Regression checks](example.hpp) compare both
paths with integer division and with uncached cosine intervals. The
two-angle comparison also applies in the cached pair routine with
exactly the same input intervals.

### When the maximum belongs to the face

A lower bound restricted to one incident type can be substantially
larger than the corresponding bound over the whole dimension. Retain
the type when the Coxeter face contains \(p\). Write \(S\) for the
old walls cutting out the face, \(J\) for their complement, \(G\)
for the original Gram matrix, and \(M=G_{SS}^{-1}\). All these
faces are compact. We use the Coxeter face criterion in
[the projection argument](../compact_projection.md#scope) only for
\(D_4\) and \(B_j\), \(2\le j\le4\). At \(p\) the projected wall
normals, before positive rescaling, are
\[
 u_i=n_i-\sum_{a\in S} (M G_{Si})_a n_a,\quad i\in J .
\]
They have positive heights \(\eta_i=x\cdot u_i\) since \(M\)
has nonnegative entries and \(G_{Si}\le0\). Their duals on this
space are the original \(\omega_i\) for \(i\in J\).

The centre projects to a relative interior point. Indeed projection
off \(S\) adds a nonnegative combination of the incident normals
to \(p-x\), preserves its inner products with points on the face
and keeps the other wall inequalities strict. It is timelike,
and normalization does not change the maximizer. With \(x_J\) the
component of \(x\) orthogonal to \(S\), the projected functional has
representative \(p-x_J\). Hence any lower bound \(b\) for that
incident type gives both comparisons
\[
 \xi_S^\top M \xi_S\le e-b,\qquad
 b\le |x_J|^2=\sum_{i\in J}\eta_i\sqrt{C_{ii}}\,X_i
     \le\sum_{i\in J}\eta_i\sqrt{C_{ii}}\,\overline X_i .
\]
Here \(\xi_i=x\cdot n_i\), and the last term uses the current
upper intervals on the original dual heights. The first comparison
is a positive semidefinite condition. Its linear rows use
Cauchy on the projected part in the span of \(S\). The second
is linear after fixing the upper endpoints.

| Main component | Removed nodes | Projected main component |
|---|---|---|
| \(B_r\) | \(B_j\) at the double end | \(B_{r-j}\) |
| \(D_r\) | branch and its three neighbours | \(B_{r-4}\) |
| \(E_7\) | branch and its three neighbours | \(B_3\) |
| \(E_8\) | branch and its three neighbours | \(F_4\) |

The orthogonal factor is unchanged. The
[scope checker](../../../scripts/check_compact_energy_scope.py)
eliminates the stated nodes in a rational Gram matrix, checks the
squared cosines and the sign of every entry and compares the mask
to the run. In type \(B\) take the short normal to have squared
length one, the others two. In \(D,E\) take squared lengths two.
All edges then have product \(-1\). The check matches only completed
lower-dimensional runs with exactly those labels. The separate
controls use the same convention of a strict interior centre.
No test on one incident type authorizes the corresponding
unrestricted radius.

## Taking one Coxeter face through the same maximum

Suppose the incident diagram at the chosen farthest vertex is
\(E_{n-2}+I_2(7)\) for \(n=9,10\). Intersect the pair with label
seven. The resulting \((n-2)\)-face is compact and Coxeter by
[the two-wall descent](linear_program.md#descending-two-dimensions).
Its incident normals at \(p\) are the original \(E_{n-2}\) normals,
since the two components are perpendicular.

Write \(x=x_E+x_I\) in the two mutually perpendicular components
of \(p^\perp\). Restricting \(F\) to the face gives the functional
represented by \(p-x_E\). Its centre on normalization belongs to
the relative interior of that face. Indeed projecting the original
centre off the pair adds a nonnegative combination of those normals
and leaves every other wall inequality strict. The maximum remains
at \(p\), since it was a maximum on the whole chamber. Consequently
a complete lower bound \(91/100\) on \(|x_E|^2\) for this particular
incident type combines with the [two-dimensional
price](../compact_native_fork.md#small-rank-inputs)
\(|x_I|^2\ge9/100\). This would exclude the case. The argument only
uses the marked type at the maximum and does not require a universal
radius of \(91/100\) in dimension \(n-2\).

For the numerical two-dimensional price in this case, let
\(c=\cos(\pi/7)\). Different closing walls would already cost
\(J(c)>9/100\) by the two-direction comparison. With one common
wall the rank reduction supplies a nonzero contact on this component.
Call it \(a\ge1/2\), and let the contact on the other node be \(b\ge0\).
Along that other axis the squared tangent of the edge is at least
\[
  1-\frac{(1-a^2)(1-c^2)}{(b+ca)^2}
       \ \ge\ 4-3/c^2\ >\ 3600/11881 .
\]
The first inequality drops the nonnegative cost on the large
component. For the last comparison \(c>9009/10000\), by the
increasing cubic \(8u^3-4u^2-4u+1\) on \([4/5,1]\) with root \(c\).
The right side is \(T(9/100)\), giving the claimed price.

### A common comparison for alternative closing walls

For every direction still to be closed, the list of alternatives
covers the actual wall. Each surviving alternative \(r\) gives
intervals \(I_{ri}\) for the same \(X_i\). Thus, for two indices
and signed coefficients, we can impose
\[
 aX_i+bX_j\ \ge\
       \min_r\,\inf(a I_{ri}+ b I_{rj}).
\]
Likewise for caps \(s_r\cdot x\ge h_r>0\), \(|s_r|=1\), any proposed
direction \(m\) with \(k_r=m\cdot s_r\ge0\) gives
\[
 m\cdot x\ \ge\
 \min_r\bigl(k_r h_r-\sqrt{|m|^2-k_r^2}\,\sqrt{e-h_r^2}\bigr).
\]
The second inequality follows by resolving both vectors parallel
and perpendicular to \(s_r\). The
[implementation](mutual.hpp) can try to improve the direction by
following a minimizing point on the least favourable cap. It uses
the resulting dyadic vector only after rechecking all the signs
and every term under the minimum. This gives a linear comparison
on the whole disjunction. Errors in proposing the multipliers can
lose a row but cannot certify it.

## A two-by-two cone with retained contacts

Let distinct closing walls have disjoint openings at \(i,j\).
Write \(u=y_i/\sqrt{D_i}\), \(v=y_j/\sqrt{D_j}\) for their
parameters. In the
[original chart](coverage.md) put \(h=\sqrt{1-q_i}\),
\(k=\sqrt{1-q_j}\) and denote the two residual vectors by \(R,S\).
They are nonnegative combinations of old normals and perpendicular
to their respective unit duals. In unit wall scale we have
\[
 c=\frac{\cos A\,p-U_i}{u}-R,\quad \sin A=h u,\qquad
 d=\frac{\cos B\,p-U_j}{v}-S,\quad \sin B=k v.
\]
All angles are in the first quadrant. Given \(g\le -c\cdot d\),
define
\[
 P_g(u,v)=K+u R\cdot U_j+v S\cdot U_i+uv(R\cdot S+g).
\]
Consequently \(\cos A\cos B\ge P_g\), and
\[
 \cos(A+B)\ \ge\
 \max\{P_{g-hk},\,2P_g-1\}.
\]
This uses \(\cos(A-B)\le1\). A bilinear function on a rectangle
has its minimum at a corner. Take a lower bound \(r\in[-1,1]\)
by these two corner checks. A value above one rules out the cell.

Set \(t=\sqrt{(1+r)/2}\), \(s=\sqrt{(1-r)/2}\).
The edge comparisons give
\[
 X_i\ge \frac{\cos A}{1+\sin A}=
 \tan\left(\frac{\pi}{4}-\frac A2\right),
 \qquad
 X_j\ge \tan\left(\frac{\pi}{4}-\frac B2\right).
\]
Adding the arctangents yields
\(s(X_i+X_j)\ge t(1-X_iX_j)\). Equivalently, for \(t>0\),
\[
 \begin{pmatrix}tX_i+s&1\\1&tX_j+s\end{pmatrix}\succeq0 .
\]
The cone is automatic for \(t=0\). Each test vector
\((a,-b)\) supplies the linear row
\(t(a^2 X_i+b^2 X_j)\ge 2ab-s(a^2+b^2)\).

There is a second price if every wall has height at most \(H\).
Use \(\overline u\) for the upper endpoint. Nonnegativity of
the old heights gives
\[
 X_i+\overline u\,F(R)\ \ge\ \cos A-(H/h)\sin A .
\]
The second axis has the analogous price with \(\overline v\).
The [implementation](rotation.hpp) checks that both right sides
stay nonnegative on the whole angle rectangle. Thus their
nonnegative combinations are decreasing and concave, and the same
two ends as in the preceding angle-sum argument suffice. These
comparisons use the very same old height vector, also when several
residual supports overlap.

## Recovering contacts with the removed normals

An incident type on a compact Coxeter face may admit more chambers
than are possible in the ambient problem. In the through-face tests
we can remember just how a side of the face meets the removed walls.
The marked indices and the ambient dimension are part of this test.

Let \(S\) have type \(D_4\) or \(B_j\) with \(2\le j\le4\).
Write \(M=G_{SS}^{-1}\) in unit scale. Every side normal of the
face is the normalized projection of an actual unit wall \(w\)
meeting the face. With \(\beta_i=-w\cdot n_i\), put
\[
 W=w+\sum_{i\in S}(M\beta)_i n_i,\qquad
 \sigma_w^2=1-\beta^\top M\beta,\qquad c=W/\sigma_w .
\]
The intersection of that wall with \(S\) is spherical. Since \(S\)
is connected, a second nonzero entry of \(\beta\) would make a
cycle. The diagonal entries of \(M\) are at least two, so every
nonzero entry is exactly \(1/2\). The possibilities are as follows.

| \(S\) | Allowed attachment | Corresponding \(\sigma_w^2\) |
|---|---|---|
| All | None | \(1\) |
| \(D_4\) | Any one leaf | \(1/2\) |
| \(B_2\) | Either end | \(1/2\) |
| \(B_3\) | End away from the double bond, or the other end | \(1/2,\ 1/4\) |
| \(B_4\) | End away from the double bond | \(1/2\) |

For \(D_4\) the inverse has diagonal entries two at the leaves
and four at the centre, with entries one between different leaves
and two between a leaf and the centre. In the order from the long
end of \(B_j\), \(M_{ab}=2\min(a,b)\) for \(a,b<j\),
\(M_{aj}=\sqrt2\,a\) for \(a<j\), and \(M_{jj}=j\).
These formulas are checked by multiplication.

For projected normals \(c,d\) with lifts \(w,v\), the identity
\[
             -w\cdot v=\sigma_w\sigma_v(-c\cdot d)
                                   -\beta^\top M\gamma
\]
tests all contacts, with \(\gamma\) the contact column for \(v\).
The right side must be zero, a finite Coxeter cosine or greater
than one. For instance on a \(D_4\) face, a simple bond cannot join
an attached wall to a perpendicular one, since the ambient cosine
would be \(1/(2\sqrt2)\). This excludes a single wall joined
simply to both ends of the projected \(F_4\) at an \(E_8\)
vertex. Only one of those ends is attached.

For the old projected normals the attachment is prescribed. The
last node of the projected \(B\) chain in the first two rows of
the [type table](#when-the-maximum-belongs-to-the-face) attaches
at the exposed end. With the \(E_7\) order reversed on the surviving
chain, the first two of the \(B_3\) nodes attach at different leaves.
At \(E_8\) these are nodes three and four of the \(F_4\) chain.
The separate factor lies perpendicular to the removed nodes.
Each new wall is allowed every attachment in the table. Check
against all old normals, then require a common choice for each
new wall in the pairs tested together. A truncated test retains
the branch. No diagram symmetry is imposed on the labelled face.

The small component, if present, is unchanged. Its
[pure common opposite](../compact_small_side.md) is perpendicular
to the entire old large component. It projects to itself, still
closes every edge on the small component and has no contacts with
the old projected main component. It stays disjoint from the old
singleton when there is one. The squared norm on the unchanged
component is less than \(227/1000\) for the singleton and
\(2679/10000\) for the dihedral, by the same reduction. In the
case with old label seven it is less than \(1/5\), as explained below.
These extra conditions are confined to the tests recording the
original ambient case.

### Two height bounds on this face

Let \(\xi\) be the vector of heights on \(S\). Suppose we test
the alternative \(|x_J|^2<b\), using the notation above. From the
previous ambient bound \(E\ge p_0\) we obtain
\[
                \xi^\top M\xi\ \ge\ (p_0-b)_+ .
\]
Here \(p_0=9/10\) in dimension nine and \(19/20\) in dimension
ten. These inputs come from the parent model. For an attached
wall with attachment \(a\), the projected height satisfies
\[
 F(c)\ \ge\ \frac{\sum_j M_{aj}\xi_j}{2\sigma_w}
        \ \ge\ \frac12\sum_j\sqrt{M_{jj}}\xi_j
        \ \ge\ \tfrac12\sqrt{(p_0-b)_+}.
\]
The middle inequality is the entrywise comparison
\(M_{aj}^2\ge \sigma_w^2 M_{jj}\) in the displayed inverses.
The last follows from the triangle inequality on the dual basis.
For a perpendicular wall \(F(c)=F(w)\le11/20\).
For two perpendicular lifts their ambient contact is unchanged,
so both the simple-bond comparison and the ambient multiple-bond
projection bound continue to apply. In the latter case the cost
allowed on their two normals is \(1-4/5\) in dimension nine or
\(1-17/20\) in dimension ten. For a perpendicular wall against
an attached wall with projected contact \(h\), the actual contact
is \(\sigma h\), where \(\sigma\) refers to the attached wall.
Even when the sides are disjoint on the face this may give a
multiple bond upstairs. In particular \(h=\sqrt2\cos(\pi/5)\)
with \(\sigma^2=1/2\) gives
\(F(w)\le\sqrt{1/5}\sin(\pi/5)\) on the perpendicular wall in
dimension nine. For a disjoint pair upstairs with
\(g=\sigma h>1\), the two feasible feet of the common
perpendicular give \(F(w)\le\sqrt{1-1/g^2}\).
Take the largest valid upper bound over all allowed attachments,
using the original height cap if an angle remains uncertain.

### A face cut out by the pair with label seven

In \(E_7+I_2(7)\) any wall meeting the face cut out by the pair
must be perpendicular to both its nodes. The inverse diagonal of
the pair is \(1/\sin^2(\pi/7)>4\). Thus every wall in the face
is an actual ambient normal and the preceding upper comparisons
hold. There is also a third actual wall \(d\) closing both old
dihedral directions, perpendicular to \(E_7\), by the
[small partner argument](../compact_small_side.md).

In fact these three walls form the triangle of angles
\(\pi/2,\pi/3,\pi/7\). The squared energy on the dihedral factor
is below \(1/5\) by the seven-dimensional comparison. Write
\(c=\cos(\pi/7)>9/10\) and call the two contacts of \(d\)
\(a,b\), with the larger first. They cannot both be zero. If
\(a\ge1/\sqrt2\) or \(b\ge1/2\), then
\[
    1-\frac{(1-a^2)(1-c^2)}{(b+ca)^2} > \frac59 .
\]
The edge argument in the preceding section would give dihedral
energy greater than \(1/5\). Thus \(a=1/2,\ b=0\).

The time coefficient of \(d\) at the original maximum is
\(\lambda=\sqrt{1/(4(1-c^2))-1}\). For a unit closing wall
\(w=s p-v\) in the \(E_7\) face, its spatial part is entirely
in the \(E_7\) space. It follows that \(-d\cdot w=\lambda s>0\).
Test this contact against the entire Coxeter spectrum. If it is a
multiple bond with cosine \(g\), then \(F(w)\le\sqrt{(1-g^2)/5}\)
by the ambient two-wall projection. If \(g>1\), the common
perpendicular gives \(F(w)\le\sqrt{1-1/g^2}\).
This additional information applies only to the indicated
ambient extension.

### Carrying the first edge through the face

It is sometimes cheaper to check a label interval on the smaller
face. We allow this for \(D_9,D_9+A_1,D_{10},B_9,B_8+A_1\)
and for the seven-dimensional face perpendicular to \(I_2(7)\)
in \(E_7+I_2(7)\). In these cases the first old normal is
perpendicular to \(S\), and its index is unchanged. Its opposite
on this edge is also perpendicular to \(S\). Indeed after deletion
of the first old node, every diagonal of the remaining inverse
on the removed nodes is at least four. A nonzero contact would
contradict positive definiteness of the replacement. In the
\(D_r\) case the remaining rank is \(r-1\ge8\), so both spin
diagonals are \((r-1)/2\ge4\). In \(B_r\) the terminal diagonals
are read from the preceding formula. In the dihedral case use the
inverse of the unchanged pair.

The axis is an edge of the face and the same actual wall closes
it. Its label, including the disjoint alternative, is unchanged.
The condition of no additional contacts is unchanged too, since
every remaining old normal is projected by adding removed normals
and positively rescaled. The dual vector of the first old normal is
unchanged, so the reciprocal opening \(y_1\) is unchanged. For a
disjoint opening this also follows from \(y_1=D_1/v_1\), where
\(v_1\) is the coefficient of the first old normal in the spatial
part of the actual unit closing wall. All removed coefficients can
be cleared without changing \(v_1\).

The [verification routine](../../../scripts/check_compact_energy_scope.py)
requires every literal of a transferred event to follow from the
corresponding ambient event. A bound on an interval cannot be
used on a larger interval. When complete exclusion comes from
several intervals the same binary coverage rule applies as in
the original wall comparison.

### The facets given by attachments to a double end

For \(S=B_2\) or \(B_3\), a projected side with an attachment
meets every neighbour at either \(\pi/2\) or \(\pi/4\).
For a perpendicular neighbour use the contact formula and the
possible lengths \(1/\sqrt2,1/2\). For a second attachment at
the same node the correction alone precludes a meeting. For
different nodes of \(B_2\) the correction is \(\sqrt2/4\) and
the product of the lengths is \(1/2\). This leaves only projected
cosine \(1/\sqrt2\). For different nodes of \(B_3\) the product
of the lengths is already \(\sqrt2/4\).

This side of the projected chamber is itself Coxeter. Indeed
when projecting off its normal, adjacent sides defining an angle
on it cannot both have cosine \(1/\sqrt2\) with it, by positive
definiteness of the three normals. If exactly one does, the
angle cosine of the other two increases by the factor \(\sqrt2\).
It stays below one, hence becomes zero or \(1/\sqrt2\).
If both are perpendicular the angle is unchanged.

Consequently for a projected side normal \(c\) of this kind
the test \(|x_J|^2<e\) implies
\[
              F(c)^2\le e-b_{k-1},
\]
where \(k\) is the face dimension and \(b_d\) the radius price
in dimension \(d\). The same projection onto a pair of projected
walls meeting with a multiple bond costs at most \(e-b_{k-2}\).
Use \(b_6=143/200\), \(b_5=448/1000\), and apply only comparisons
of dimension at least five. These are applications of the radius
inequality on the projected chamber with its own centre.

## The two feet use the same disjoint distance

Fix one opening with the [disjoint chart](coverage.md#complete-contact-domain).
Write \(\xi_i\) for the old height, \(d\) for the new unit height and
\(H\) for a common cap, using \(H=1\) if no smaller one is known. A tested upper bound
on the squared norm also gives its square root as a common cap by
projecting the centre onto each wall. The ambient cap on a projected
pair may be used directly when both walls are unchanged.
For \(u=1/\mu=y/(1-\rho y)\) and \(r=\sqrt{1-u^2}\), the feasible
feet on this pair supply
\[
           d+u\xi_i\le r,\qquad \xi_i+u d\le r .
\]
Both heights are nonnegative. Put \(D=C_{ii}\) and \(k=1-q\).
For any nonnegative price \(p\) and upper endpoint \(Y\) of the
opening interval we therefore have
\[
   (C_{i*}+Y R)\xi-p\xi_i
          \ \ge\ \sqrt{D-k y^2}-(y d+p\xi_i).
\]
Indeed the new wall identity gives equality at \(Y=y\), and
\(R\xi\ge0\). Here the row \(C_{i*}\) and \(R\) act by ordinary
coefficient pairing with the old heights.

To remove \(y\), take a closed subinterval \([a,b]\) and a lower
bound \(v\ge0\) for \(u\) obtained from \(a\). Put
\(s=\sqrt{1-v^2}\) and \(M=\min(s,H)\). For nonnegative \(A,B\)
the two rows above give
\[
  b d +p\xi_i \le (A+B)s+
        M\big[(b-A-vB)_+ +(p-B-vA)_+\big].
\]
For \(b\ge vp,\ p\ge vb\) one may also use
\((b+p)s/(1+v)\), by cancelling both coefficients.
At \(v=1\) the heights vanish.
The [calculation](wall.hpp) takes the least upper bound offered
on each subinterval, subtracts it from a lower bound for
\(\sqrt{D-k b^2}\), and takes the minimum over the union.
The result is a linear row on the original variables. In particular
a stronger comparison on the centre does not imply a longer edge.
The [control](example.hpp) tests the measured distances as well
as the entire unknown distance intervals on the eight-dimensional
example.

## Testing a step away from the projected chamber

The projected study can sometimes use an ambient displacement
perpendicular to the entire face. Suppose \(q\) is a vertex of
the face with every incident wall perpendicular to the removed
normals \(S\). These walls and \(S\) are an ambient vertex,
since they all contain \(q\) and their ranks add up to the
ambient dimension. Suppose some step in the span of \(S\) has
tangent at least \(t\). Writing \(x_S,x_J\) for the perpendicular
pieces of the original \(x\), evaluate \(F\) at tangent exactly
\(t\) to obtain
\[
 F(q)\le\sqrt{1-t^2}+t |x_S|,\qquad
 |x_S|\le\sqrt{1-|x_J|^2}
      \le\frac{1-v\cdot x_J}{\sqrt{1-|v|^2}}
\]
for every \(v\) in the surviving space with \(|v|<1\). The last
inequality is Cauchy on the upper unit hemisphere. This is a
linear bound on the surviving heights. The
[vertex calculation](shift.hpp) can use a proposed centre as \(v\),
provided the upper bound on its squared norm is strictly below one.

### The branch with four nodes

When \(S=D_4\), we may take \(t^2=2/(1+\sqrt3)\).
Indeed if two adjacent nodes have different opposite walls, their
dual correlation is \(1/\sqrt2>1/\sqrt3\). The earlier calculation
uses the weaker value. See also the [stronger estimate](#four-directions-at-a-branch).
Use the
[two-direction comparison](../compact_projection.md#releasing-two-directions).
Otherwise one wall closes the four directions. A minimal
nonspherical subset must contain all four and this new wall.
By the order bound for Lannér diagrams these five are the subset.
The fifth wall can attach only to one leaf with label five.
Two attachments would give a cycle on a proper subset. At the centre
a simple attachment gives the affine star and a larger one
already fails after removing a leaf. At a leaf a simple attachment
gives \(D_5\), a double one gives a zero pivot, and a label six
or more fails on a three-node path. Writing \(a=\cos^2(\pi/5)\),
the squared time is at least \(2a-1\). Deletion of another leaf
retains cost at least \(3a/2\). Thus a step has squared tangent at
least \((2a-1)/(2a-3a/2)>2/(1+\sqrt3)\).
Every old attached projected normal \(c\) also gives the linear
bound \(|x_S|\le 2 F(c)\) as in the height comparison above.

### The pair with label seven

Assume the old farthest vertex has type \(E_7+I_2(7)\). Write
\(c=\cos(\pi/7)\), \(b=1/(4(1-c^2))\) and
\(\lambda=\sqrt{b-1}\). At any projected vertex \(q\) all seven
incident walls are perpendicular to the pair. Use the trial value
\[
                  t_*^2=\frac{b-1/2}{bc^2}.
\]
Different closing walls supply \(2c/(1+c)>t_*^2\) for the squared
tangent of a step in this plane. For a common wall \(e\) call
the larger and smaller contacts with the pair \(A,B\). Let \(M\)
be the inverse Gram on the seven incident walls \(W_i\), let
\(\gamma\) be their contact column with \(e\), and
\(g=\gamma^\top M\gamma\). Both endpoints are spherical after
deleting the released node. Along the edge retaining the larger
contact the squared tangent is
\[
               1-\frac{(1-A^2-g)(1-c^2)}{(B+cA)^2}.
\]
This is at least \(t_*^2\) for \(A\ge1/\sqrt2\), for \(B\ge1/2\)
or for \(g\ge1/2\). To see this use \(c>9/10\) and \(A\ge1/2\),
and substitute the smallest allowed values of \(A,B,g\) in each
case. The two contacts cannot both be zero since \(e\) closes the
directions in their span.

The sole remaining pattern has \(A=1/2,B=0\) and \(g<1/2\).
Every inverse diagonal is at least one, so \(\gamma\) is zero or
has a single entry \(1/2\). Let \(V\) be the unit dual of the
attached node of the pair. The candidate wall must be
\[
 e=sq-\sqrt b\,V-\sum_i (M\gamma)_i W_i,\qquad
 s=\sqrt{b-1+g}.
\]
The larger step has tangent \(s/(c\sqrt b)\). Check the contact
of this wall against every known exterior projected normal \(w\),
using \(s(-q\cdot w)-\gamma^\top M(-W\cdot w)\).
The old triangular wall \(d=\lambda p-\sqrt b\,U\) has contact
with \(e\) equal to
\[
    \lambda\left(s(-p\cdot q)-\gamma^\top M(-W\cdot p)\right)
       -b(U\cdot V).
\]
Here \(U\cdot V\) equals one or \(c\). Test the full spectrum in
both cases and allow contact \(-1\) for the identical wall when
\(U=V\). All remaining cases must be included in the minimum
with \(t_*\). We may use \(|x_S|\le\sqrt{1/5}\) independently
of the tangent support above. The [arithmetic test](example.hpp)
retains the old triangle at its own vertex and checks a second
synthetic input that excludes this candidate.

## Matching alternative proofs on the first edge

The binary coverage check normally uses one source version and
orientation. It can also combine different proofs on the first edge
of \(D_{10},D_9+A_1,D_9,B_9,B_8+A_1,E_7+I_2(7)\).
Every diagram permutation used in these six cases fixes that edge.
Only finiteness, the label cutoff, a single nonzero old contact or
the opening parameter may be tested. The through-face argument
above checks that each such predicate is unchanged. The checker also
requires identical source hashes for the split, its metric and
number representation, and the diagram symmetries in all parts of
such a proof. Each leaf receives its own original scope and control
checks. A closed branch does not certify any sibling.

### Repeating the same contact test at a different vertex

At a later projected vertex \(q\) with incident normals \(W\)
and inverse Gram \(M\), a proposed new wall in projected unit
scale has the form
\[
   e=sq-\sum_i (Mu)_i W_i,\qquad u_i=-e\cdot W_i .
\]
The attachment test against incident and exterior walls uses
the same classes as at \(p\). If its lift must be perpendicular,
its height is at most \(11/20\). If its lift must attach, use the
lower bound from the removed energy. Either inequality refers to
the original \(F\).

In the case with label seven, put \(h=-W\cdot p\) and
\(C=-p\cdot q\). The third triangular wall gives the required
positive contact \(\lambda(sC-u^\top M h)\). For a disjoint
opening at the new vertex, the scaled formula of the chart gives
\[
 \lambda C\sqrt{M_{ii}-(1-q_i)y^2}
       \ \ge\ \lambda(Mh)_i+
                      y(\lambda R^\top h+1/2).
\]
Here \(q_i\) is the retained cost, \(R\) the retained coefficient
vector, and the wall scale is \(y\). Squaring gives the same
quadratic comparison as for an ordinary exterior wall.
For an interval of contacts spanning one, take the larger of
the finite and disjoint height bounds. On each part use the least
allowed cosine or greatest possible disjoint contact respectively.
The [opening calculation](wall.hpp) may do this on each subinterval
before taking the minimum for the linear row.

## Reusing a common-wall calculation

For a component at another vertex, the
[comparison](shift.hpp) uses a spanning tree unless every axis has
one common opposite. In the second case each contact of that
opposite is finite. It meets each incident wall at an endpoint
retaining that wall. A table can preserve the possible contact
columns and the lower bound on the largest step for each.

Fix the vertex inverse Gram \(C\), its interval bounds, the
bond mask, the dual lengths, the pivot \(i\), the group of
directions and an upper value for the step of interest. For
each assignment on the retained normals let \(R\) denote the
retained coefficient vector, \(k\) the remaining squared length
and \(a\) the axial contact plus its correction. The squared time
is \(s^2=C_{ii}a^2-k\). Write
\[
              A_j=(a C_{ij}+R_j)/\sqrt{C_{jj}} .
\]
The ratio \(s/A_j\) increases in \(a\) for \(s>0,A_j>0\).
After clearing positive factors the sign of the derivative is
that of \(a C_{ii} R_j + k C_{ij}\). Thus a group step
already too large stays too large at higher axial labels.

To use a saved column, compare its contact with every actual
exterior wall and its forced axes with the already assigned ones.
Previously known opposites are also tested directly. Test allowable
attachments again when the vertex belongs to a projected face.
Only the table of unconditioned alternatives can be reused.
The cache checks exact equality of all input endpoints, the
discrete data and the label cutoff. A collision only replaces a
table. An incomplete table returns the lower bound zero.
The [control](example.hpp) conceals a common opposite at each
opportunity among the 41 vertices of the known chamber and checks
that the true largest step is retained on both calls.

In the cases with a singleton one may transfer its opening
parameter as well. Both the old singleton normal and its
perpendicular closing partner are unchanged, and the singleton
still has inverse diagonal one. Thus its parameter is the reciprocal
of the same disjoint contact. The audit converts the last index
of the face into the last index of the ambient chamber before
comparing the two intervals. It keeps both labels in that record.

## Keeping all pairwise choices of length consistent

One may refine the three-opening bound by splitting several
disjoint parameters into intervals at once. Use
[equation (1)](#three-simultaneous-distances) from the common
chart. The difference
\[
   h(x,y)=s_i(x)s_j(y)-C_{ij}-u x-v y-wxy
\]
is nonincreasing in each coordinate on the admissible domain.
Indeed both scaled times are nonincreasing, and \(u+wy\) and
\(v+wx\) are nonnegative products of residual coefficients
and old contacts. Thus the two diagonal corners enclose \(h\)
on a rectangle. This holds throughout the
enclosing unit square, even past the last admissible disjoint
contact. In fact \(\rho=-G_{iS}R\) obeys
\(\rho^2\le (1-1/C_{ii})q<1\) by Cauchy in the retained Gram,
so the scaled axial contact \(1-\rho x\) stays nonnegative.
The implementation uses this test on the unit square.

The [contact test](fan.hpp) keeps an ordered pair of intervals
only if the range of \(h\) can meet \(xy\) times the contact
spectrum and the previously established contact bounds. It then
deletes a pair if some third axis admits no interval compatible
with **both**. Keep the transpose table synchronized. An induction
on deletions shows that every actual tuple retains all of its pairs
and all its individual intervals. One may take the interval hull
of the survivors at any stage. No completion of the propagation
or test of numerical feasibility is needed for this implication.

The [control](example.hpp) constructs transverse parts and lengths
before computing their contacts. It verifies retention of the
chosen lengths, including when \(w<0\). It also tests an impossible
triple with \(C_{ii}=1\), \(k_i=1\), zero cross terms and lengths
in \([1/5,4/5]\). With \(r_i=\sqrt{1-y_i^2}/y_i\) the requirements
\(r_1r_2=r_2r_3=2\) and \(r_1r_3=16\) would give \(r_2=1/2\),
whereas \(r_2\ge3/4\).

### Separate caps at the two feet

A smaller height cap known only for the new wall applies just to
the coefficient of that height. In the
[disjoint comparison](#the-two-feet-use-the-same-disjoint-distance)
replace the two residual terms by
\[
 \min(s,H_{\rm new})(b-A-vB)_+
       +\min(s,H_{\rm old})(p-B-vA)_+ .
\]
In particular the contact with the third triangular wall can
improve \(H_{\rm new}\) while the old wall keeps its original
cap. The control sets the reciprocal contact to zero and tests
a possible old height of one when the new wall is limited to a
tenth. The scope checker requires this separate control for any
triangular comparison using these foot prices.

### Linear prices from the same interval tables

Fix an axis \(i\). For a retained interval \(B\) and a partner
axis \(j\), let \(D_j(B)\) consist of all intervals compatible
with \(B\). For \(i\) itself use \(D_i(B)=\{B\}\). If
\(l_j\cdot\xi\ge h_j(C)\) whenever axis \(j\) is in interval
\(C\), the following linear comparison holds for any subset \(T\)
of axes containing \(i\).
\[
 \left(\sum_{j\in T}l_j\right)\cdot\xi
       \ge \min_B\sum_{j\in T}\min_{C\in D_j(B)} h_j(C).
\]
Every actual choice supplies one such \(B\). A missing interval
in an unfinished table gives no row from that choice of axes.

For \(y\in[a,b]\) within the original range \([L,U]\) write
\(s(y)=\sqrt{D-ky^2}\), \(X=x\cdot U_i\) and \(Z=R\cdot\xi\).
Three usable inequalities are
\[
 \begin{aligned}
 X&\ge s(b)/(\sqrt D+\sqrt k\, b),\\
 X+UZ/\sqrt D&\ge \big(s(b)-b H\big)/\sqrt D,\\
 -X-LZ/\sqrt D&\ge -s(a)/\sqrt D .
 \end{aligned}
\]
The first is the edge comparison. The others use
\(\sqrt D X+yZ=s(y)-yF(w)\) with \(w\) the unit closing wall.
Here \(H\) can be reduced to \(\sqrt{1-u^2}\) if \(u\) is a
lower bound for the reciprocal disjoint contact. The choice of
\(T\) may favour the axes with a gain on the interval that is
least informative by itself. The [test](example.hpp) takes
three orthogonal axes with \(y=5/8\). It checks the new linear
rows at all eight choices of extreme heights.

## Displacements in directions removed by projection

Returning to the original ambient chamber does not require new
distance variables for all the removed axes. A wall visible in the
projected problem already gives a displacement on every one of them.
We give the inequalities for an extension by \(D_4\) or \(B_j\).

Use \(S,M\) and the unit projected normals \(c_i\) as in
[the attachment calculation](#recovering-contacts-with-the-removed-normals).
Write \(C\) for their inverse Gram. Denote their duals by
\(\omega_i\), and let \(\Omega_h\) denote the dual within the
removed span to \(n_h,\ h\in S\). If the old surviving normal
\(i\) has attachment column \(\beta_i\) and projected length
\(\sigma_i\), put
\[
      a_i=(M\beta_i)_h/\sigma_i,\qquad
      V=\sum_i a_i\omega_i,\qquad L^2=M_{hh}+a^\top C a.
\]
Then \(\Omega_h+V\) is the original ambient dual of \(n_h\).
Its product with an old wall indexed by \(i\) outside \(S\)
is \(-(M\beta_i)_h+\sigma_i a_i=0\). The other products
follow from the orthogonal decomposition. Its normalized height
is \(X_h=(F(\Omega_h)+F(V))/L\).

Take a projected wall \(sp-\sum_i v_i c_i\) at scale \(z\).
If its actual lift has column \(\beta\) and projected length
\(\sigma\), the coefficient in the original normalized dual
direction at \(h\), at the same time scale, is
\[
            A=\big(a^\top v+z(M\beta)_h/\sigma\big)/L.
\]
The [shadow comparison](coverage.md#complete-contact-domain)
therefore gives
\[
                 X_h\ge J\big(\min(s/A,A/s)\big),
\]
with zero lower bound when \(A=0\). Also \(X_h\le s/A\)
when \(A>s\). Indeed clearing the other original incident normals
from the scaled lift adds nonnegative multiples of them, giving
\(F(sp-AU_h)\ge0\) for the original unit dual \(U_h\).
Take the weakest conclusion over all possible attachments.
The [control](example.hpp) recovers all four
removed dual lengths, their heights and the shadow coefficients
on the actual \(D_4\) face of the eight-dimensional chamber.

If \(A<s\), the lifted wall cannot close that direction. Its
closing axes \(i\) in the projected chamber are also its ambient
closing axes outside \(S\). Hence for each of these \(i\)
\[
 X_h+X_i\ge(1+K)\sqrt{J(K)},\qquad
 K=\frac{(Ca)_i}{L\sqrt{C_{ii}}}.
\]
Indeed the [two-axis argument](../compact_projection.md#releasing-two-directions)
bounds the norm of the projection of \(x\) to this plane below
by \(\sqrt{J(K)}\). That projection lies in the cone generated
by the two unit duals. To see this clear all other normals from
\(x\), subtracting its projection on those normals. The two
retained inner products can only increase by inverse positivity.
Each of the two generating unit vectors has product \(1+K\)
with their sum. The triangle inequality proves the assertion.

### Eliminating the remaining height

Write \(m_j=M_{hj}\). We can upper bound \(F(\Omega_h)\) by
\[
 \sqrt{M_{hh}}\sqrt{1-b_k},\qquad
 \sqrt{M_{hh}}\frac{1-tX_i}{\sqrt{1-t^2}},\qquad
 2\sigma_i\left(\max_{j\in S}\frac{m_j}{M_{\ell j}}\right)F(c_i).
\]
Here \(b_k\) is the unrestricted radius bound on the projected
chamber, \(0<t<1\), and the final inequality applies only to a
projected side attached at \(\ell\). The first two follow from
\(|x_S|^2\le1-|x_J|^2\), the last from
\(F(\Omega_\ell)\le2\sigma_i F(c_i)\) and nonnegative removed
heights. A new wall known to attach also gives the last bound,
using the largest coefficient among its possible attachments.
In the upper comparison for \(X_h\), use
\[
 F(\Omega_h)\ge
       \min_j\frac{m_j}{\sqrt{M_{jj}}}\sqrt{(p_0-e)_+}.
\]
This follows from the triangle inequality on the dual basis
as in the preceding height argument.

With just one old attachment in \(D_4\), the two unused leaves
give identical surviving coefficients, lengths and correlations.
The possible new attachments are closed under exchanging these leaves.
The old contact tests keep both classes under this swap. Intersecting
an interval with the recovered contact spectrum does too, since the
two leaves have the same correction against the one marked leaf.
The common lower and upper comparisons therefore remain valid with
their hidden heights averaged. Replace \(\Omega_h\) by the mean of
the two duals in the height estimates, using the corresponding
mean row for \(m\) and squared norm \(3/2\). The original
individual lengths still enter \(A\) and \(K\).

## The same removed directions at another vertex

Let \(q\) be any known vertex of the projected chamber. Its
incident unit normals \(c_i\) have inverse Gram \(C\) and duals
\(\omega_i\). In the ambient chamber the corresponding walls and
\(S\) form a vertex at \(q\). They have full rank by the orthogonal
decomposition, and all contain \(q\). As at the original vertex, put
\[
 a_{hi}=(M\beta_i)_h/\sigma_i,\quad
 P_h=\Omega_h+\sum_i a_{hi}\omega_i,\qquad L_h=|P_h|.
\]
The ambient unit duals are \(P_h/L_h\) on \(S\) and
\(\omega_i/\sqrt{C_{ii}}\) on the surviving indices. Their
correlations use
\[
 P_h\cdot P_k=M_{hk}+a_h^\top C a_k,\qquad
 P_h\cdot\omega_i=(Ca_h)_i .
\]
The [vertex calculation](shift.hpp) encloses each \(a_{hi}\) using
all possible attachments of the wall at this vertex. It can only
weaken the comparisons to allow these choices independently.

Write a known exterior wall in the projected chamber as
\(s q-\sum v_i c_i\), at scale \(z\). Its lift gives the same
formula for the coefficient \(A_h\) as in the
[original comparison](#displacements-in-directions-removed-by-projection).
The comparison at \(q\) uses \(F(q)\) in place of one on the
left-hand side of the displacement inequality. For a lower bound
\(t\) on the shadow length this gives
\[
 F(q)\le\sqrt{1-t^2}+t F(P_h)/L_h .
\]
An exterior wall closing one of two directions and missing the
other certifies different opposites. This permits the
[two-direction inequality](endpoints.md#two-different-opposites)
at \(q\), also for a pair of removed directions. For this purpose
the projected coefficient \(v_i/\sqrt{C_{ii}}\) on a surviving
direction is unchanged at the chosen scale.

Every such inequality involves a combination
\(\sum_h\lambda_hF(\Omega_h)\) with nonnegative coefficients.
In the height comparisons use the single norm
\(\sqrt{\lambda^\top M\lambda}\), or the single ratio
\[
 2\sigma_i\max_j
     \frac{\sum_h\lambda_h M_{hj}}{M_{\ell j}}
\]
times the height of an original projected wall attached at
\(\ell\). This follows by applying the two estimates above to
the sum. In particular the norm comparison always uses the
component of the centre on the **original** removed span.

The [control](example.hpp) reconstructs the vertices of a
four-dimensional face in the known eight-dimensional chamber.
At each vertex it compares lengths, functional values, correlations
and exterior displacements with those in the original ambient Gram.
It also checks the shadow inequalities using the actual vertex height.

## Two original wall heights on a projected face

A distance seen on the face can come from an ambient finite
contact even if the projected walls are disjoint. For each
possible pair of attachments compute the ambient contact \(g\)
by the lift formula. Write \(d,e\) for the unit ambient walls
and \(c,c'\) for the projected walls. Take nonnegative \(x,y\)
and set \(a=x/\sigma_d,\ b=y/\sigma_e\). Then
\[
 xF(c)+yF(c')=aF(d)+bF(e)+F(W),\qquad
 W=\sum_{j\in S}(M(a\beta+b\gamma))_j n_j .
\]
Here \(W\) is in the removed space and
\(|W|^2=(a\beta+b\gamma)^\top M(a\beta+b\gamma)\).

Use \(C=(11/20)(a+b)\) to bound the first two terms. A
positive contact gives the following additional upper bounds.

* For a simple bond, use the [ridge bound](simple_pair.md)
  to get \(\sqrt{49/80}\sqrt{a^2+b^2-ab}\).
* For \(1/\sqrt2\le g<1\), use
  \(R\sqrt{a^2+b^2-2gab}\) and
  \(R(a+b)\sqrt{1-g^2}\), with \(R^2=1/5\) in dimension
  nine or \(3/20\) in ten. The first follows by projecting to
  the span of the two normals. The second uses their separate
  height limits.
* For \(g>1\) put \(u=1/g\). Both perpendicular feet give
  \(\sqrt{1-u^2}\max(a,b,(a+b)/(1+u))\).
  Indeed the two nonnegative heights obey the two foot inequalities.
  Their feasible region has vertices at the origin, the two axial
  endpoints and the intersection with equal heights.

Take the best valid bound on each interval and the largest across
remaining alternatives. In the last step allow for the removed
height too. For any original unit dual \(U\) of the projected
face and \(\lambda\ge0\), the linear comparison is
\[
 xF(c)+yF(c')+\lambda F(U)\le
       \max_{\text{attachments}}\left(C+\sqrt{|W|^2+\lambda^2}\right).
\]
Indeed \(W\) and \(U\) are perpendicular at the original maximum
and \(|x_{\rm centre}|<1\). With \(\lambda=0\) one may instead
add \(|W|\sqrt{1-b_k}\) to \(C\) by the unrestricted radius
bound on this face. The [implementation](wall.hpp) uses the
actual projected wall scales to turn these comparisons into rows.
The [arithmetic test](example.hpp) checks the bounds separately
for simple, multiple and disjoint contacts with both unit scales
varied.

### Reusing a completed bound on the same projected face

If a test already proves \(|x_J|^2\ge b\) on this incident type,
its consequence \(|x_S|\le\sqrt{1-b}\) is available throughout
a second test on the same or a smaller region. The
[secant comparisons](secants.hpp) for the surviving heights also
apply with that value of \(b\), using the projected vertices in
the change of origin. The [scope audit](../../../scripts/check_compact_energy_scope.py)
checks earlier completed records before accepting a proof using
this option. It matches the projected dimension, the diagram at
the maximum, the attachment rule when used and each restriction.
It records the earlier proof in the dependent proof. A parent
entry at the ambient dimension gives no floor of this kind.

## Cutting a distance interval before the price calculation

On a projected disjoint opening the actual contact in the
ambient chamber is
\[
       g=\alpha (1/y-\rho)-\delta,\qquad
       \alpha=\sigma_d\sigma_e,\quad
       \delta=\beta^\top M\gamma .
\]
The possible reciprocal parameters are therefore
\(y=\alpha/(g+\delta+\alpha\rho)\). Test each possible attachment
against the other old normals as well. A zero denominator gives
no solution. The interval \(g\ge\cos(\pi/(M_0+1))\) after a finite
cutoff \(M_0\) includes **both** all larger finite labels and all
disjoint contacts. Its reciprocal image reaches zero. Keep the
hull of all images meeting the current interval, retaining every
possible attachment. On the face perpendicular to \(I_2(7)\), the
third triangular wall gives instead
\[
       y^2=\frac{\lambda^2 D}{g^2+\lambda^2(1-q)} .
\]
Its contact is positive and the final interval again reaches zero.

For two exterior projected walls substitute
\((g+\delta)/\alpha\) for the contact in the
[positive-root calculation](contract.hpp). Intersect the two
necessary interval hulls, one from the projected spectrum and one
from the ambient spectrum. One can also require that the contact
interval on a pair of cells of the [distance grid](fan.hpp) pass
both tests. The [control](example.hpp) constructs reciprocals from
contacts of all attachment types, checks the quadratic equation
against the generated lengths and tests the triangular case
separately.

## A single LP on the face and its complementary directions

Eliminating each removed height separately can lose the relation
between two walls. A [joint calculation](unfold.hpp) keeps the
original \(r\) removed heights as variables. The whole test uses
the same \(k+r\) heights as the ambient chamber. The change of
coordinates makes the Gram matrix block diagonal.

Let \(c_i\) be the unit projected incident normals, with Gram
\(G\), and let \(n_h\) be the removed normals, with Gram \(B\).
Put \(C=G^{-1}, M=B^{-1}\) and
\[
  f=(\xi,\eta),\qquad \xi_i=F(c_i),\quad \eta_h=F(n_h).
\]
The two sets of normals are orthogonal and all these coordinates
are positive. Write \(E_J=\xi^\top C\xi,\ E_S=\eta^\top M\eta\).
Every row from the face is a row on \(f\), with zero coefficients
on the second block. The energy restrictions are
\[
          b\le E_J<e,\qquad E_J+E_S<1.
\]
Here \(b\) is an already established radius bound on this face
and \(e\) is the threshold being tested. In particular
\(M_{hh}\eta_h^2\le1-b\).

### Recovering the original normals and the inverse

For \(i\le k\) let \(\beta_i\) denote the column of contacts
of the old wall with the removed normals. Put
\(a_{hi}=(M\beta_i)_h/\sigma_i\) as above. The \(i\)-th
ambient normal is
\(m_i=\sigma_i c_i-\sum_h(M\beta_i)_h n_h\).
The remaining normals are \(m_{k+h}=n_h\).
By the dual formula the ambient inverse \(D\) in this order has blocks
\[
 D_{ij}=\frac{C_{ij}}{\sigma_i\sigma_j},\quad
 D_{i,k+h}=\frac{(Ca_h)_i}{\sigma_i},\quad
 D_{k+h,k+l}=M_{hl}+a_h^\top C a_l.
\]
Every admitted projected wall has the contact and length
formulas already proved. When its attachment is uncertain,
use intervals containing the result for every attachment.
No interval endpoint is assumed to be an actual wall.

For any exterior wall \(w=s p-\sum_j v_j m_j\), at positive
scale \(z\), let \(\gamma_j=-w\cdot m_j\). Thus \(v=D\gamma\).
Its spatial part in the two blocks has coefficient vector
\[
       L(w)=\big((\sigma_i v_i)_{i\le k},\ M\gamma_S\big).
\]
The second formula follows by taking products with \(n_h\).
Consequently \(F(w)=s-L(w)\cdot f\). The wall height bounds,
the pair bounds, and the displacements on every original axis
are now ordinary linear rows on \(f\). In particular they can no
longer use different removed heights for different walls. In an
upper bound for a sum of scaled heights one may decrease the two
nonnegative multipliers, since the wall heights themselves are
nonnegative.

### Using two original directions

There is a useful extra row in the plane of two original unit
duals \(U_i,U_j\). Orthogonally project the spatial part of a
known wall \(sp-v\) onto this plane, obtaining \(A\). Its two
coordinates in \(U_i,U_j\) are nonnegative by clearing the other
old normals. A nonzero \(A\) gives the displacement
\[
     F(A)\ge |A|\,J(\min(s/|A|,|A|/s)).
\]
Indeed clearing gives \(sp-A\). When it is timelike use its
normalization, and when it is spacelike project \(p\) off it.
These points satisfy all the original wall inequalities by the
same argument as for the individual shadows. In the spacelike
case the point is proportional to \(p-sA/|A|^2\), a positive
combination of \(p\), the wall and the cleared normals.

If two distinct walls close the two axes, write \(sp-A,tp-B\)
after projection and put
\[
 \begin{aligned}
 \Delta&=A^2 B^2-(A\cdot B)^2,\\
 l&=sB^2-t A\cdot B,\qquad r=tA^2-s A\cdot B,\qquad
 m=ls+rt,\quad Z=l A+r B .
 \end{aligned}
\]
Here \(A^2>s^2,\ B^2>t^2\) and \(A\cdot B\le st\) by
acuteness, so the two coefficients are positive. When
\(\Delta>0\), the solution of the two equations
\(A\cdot y=s,\ B\cdot y=t\) is \(y=Z/\Delta\) and
\(Z^2=m\Delta\). The [two-direction construction](../compact_projection.md#releasing-two-directions)
thus gives
\[
 F(Z)\ge\sqrt{m\Delta}\,
         J\left(\sqrt{\min(m/\Delta,\Delta/m)}\right).
\]
Use this with the individual wall comparisons. A small or
uncertain positive determinant can simply lose this extra row.

### Testing the remaining opposite walls

Let \(h\) be one of the removed indices in the ambient ordering.
Any known wall with \(v_h/\sqrt{D_{hh}}>s\) closes this axis.
If this remains possible for a known wall, the search for a new
opposite on this axis may be omitted. Otherwise a **distinct**
wall must close it. The old normals other than \(h\) and the
opposite meet in a vertex. Use their spherical restriction
\[
 T_{ij}=D_{ij}-D_{ih}D_{hj}/D_{hh}\quad(i,j\ne h)
\]
extended by zero on \(h\). For the retained contacts \(b_i\),
positive entries are confined to at most one per connected component.
Indeed \(T_{ij}>0\) within each such component, and two contacts
would create a cycle. A test based on a positive lower endpoint
of \(T_{ij}\) is sufficient. The retained cost \(q=b^\top T b\)
is strictly less than one. All partial costs from nonnegative
subcolumns are lower bounds for \(q\).

Put \(R=Tb,\ \rho=(Db)_h/D_{hh}\). For finite axial contact
\(\mu\) set \(u=\mu+\rho,\ z=1\). For the disjoint case set
\(u=1,\ z=y\in[0,1/(1+\rho)]\), as in the original chart.
Both give the same formulas
\[
      v=uD_{h*}+zR,\qquad s^2=D_{hh}u^2-(1-q)z^2.
\]
Use the full finite range, including zero and the interval of
higher labels on each contact, and the entire disjoint interval.
Discard a new alternative if it closes an already assigned
surviving axis. For each known exterior wall \(w'\), use
\[
 -w\cdot w'=ss'-\gamma^\top v'=ss'-{\gamma'}^\top v .
\]
Both values must agree and the common value must belong to the
scaled spectrum. For a disjoint opening the same positive-root
calculation bounds \(y\), with \(P=v'_h\) and \(L=R^\top\gamma'\).
If \(P=L=0\), the product is strictly positive, so the right
angle can be omitted. The same contacts continue to apply when
the distance interval is subdivided.

A candidate can be removed by an exact LP comparison on its
own rows and the preceding rows on the same heights. With two
remaining lists, include the possibility of **one and the same
wall** whenever all the unit contact intervals permit equality.
Only when equality fails may one require an exterior contact
between them. Deleting a candidate with no remaining partner is
valid by induction, since an actual chamber supplies a partner
in every complete list. A work limit drops the incomplete list
from this test. Only the exhaustion of a complete list certifies
an exclusion.

### Checking the price on two blocks

Sum linear rows with nonnegative integer weights, obtaining
\(v\cdot f\ge h>0\). Put \(A=v_J^\top G v_J\) and
\(D'=v_S^\top B v_S\). For any \(r>0\),
\[
 h^2\le (A+rD')(E_J+E_S/r)
    < (A+rD')\big(t+(1-t)/r\big)
\]
when \(A+rD'>0\). Use \(t=e\) for \(r\ge1\) and \(t=b\)
otherwise. When \(A+rD'=0\) the positive right-hand side of
the linear row is itself impossible. Thus the reverse weak
inequality on the last expression certifies infeasibility.
Taking \(r=1\) gives the single ambient comparison.

The [proposal routine](../../../scripts/compact_active_set.c)
only supplies multipliers. The integer test bounds their size
by \(10^{14}\), uses at most 49,000 rows and rounds the combined
coefficients up and the right side down with a common power of
two. This is legitimate since every height is nonnegative.
Each resulting integer has magnitude at most \(2^{32}\).
For \(r=p/q\) with \(1\le p,q\le4\) the final check multiplies
the two Gram sums by \(q,p\) and clears \(10^4p q\). With
at most twelve coordinates, unit Gram entries bounded by two
and dyadic denominator \(2^{36}\), all absolute sums fit
signed 128-bit integers.

The [example check](example.hpp) obtains the two blocks from
the actual four-dimensional face, recovers the original inverse
and the individual normal heights, and identifies the actual
opposite of every removed direction among the generated alternatives.
The example uses only the general height bound one and the
common perpendicular for disjoint pairs. It keeps the known
point and rejects a trial height of \(11/10\) separately on
each block.

On the face perpendicular to \(I_2(7)\) use \(r=2\). The
incident walls of the projected chamber are unchanged, and the
known triangular wall is itself the opposite on both removed
directions. With \(c=\cos(\pi/7)\), \(b=1/(4(1-c^2))\) and
\(\lambda=\sqrt{b-1}\), the two coefficients of this wall
on the unit dual directions are \(\sqrt b,c\sqrt b\). At any
vertex \(q\) of the face they are unchanged and the time is
\(\lambda(-q\cdot p)\). Hence both give additional shadow
lengths by the individual formula. Their heights are at most
\(|x_I|\). Either may raise the step in the
[triangular comparison](#the-pair-with-label-seven).
An orthogonal triangle fixture checks ten such lengths and the
linear rows on the two restored variables.

## Transporting the two blocks to an adjacent vertex

A vertex \(q\) of the face cut out by \(S\) is also a vertex of the
ambient polytope. Moving from \(p\) to \(q\) changes the visible
incident normals \(c_i\) and leaves all the normals in \(S\) fixed.
The heights on \(S\) are therefore exactly the same variables.

Write \(H=F(q)\), let \(\tau=-p\cdot q\) and use \(f'_i\)
for the new projected heights. Each incident normal is either
an unchanged one or a known opposite, so that
\[
 f'_i=(s_i-v_i^\top\xi)/z_i,\qquad
 p=\tau q-\sum_i m_i c_i,\qquad
 H=(1+\sum_i m_i f'_i)/\tau .
\]
The coefficients \(m_i\) come from the projected inverse at \(q\).
These are the [vertex equations](endpoints.md) on the visible part.
In the case of a triangular wall its time at \(q\) is \(\lambda\tau\)
and its contacts with the unchanged-in-scale face normals are
\(\lambda s_i/z_i\), since they are perpendicular to the pair.

The [change of variables](unfold.hpp) substitutes these equations in
\[
 bH-u^\top f'-v^\top\eta\le d .
\]
Put \(h=b/\tau\). In the coefficient \(hm_i-u_i\) of \(f'_i\)
one can take a lower endpoint before dividing by \(z_i\), since
\(f'_i\ge0\). With \(l_i=(hm_i-u_i)/z_i\), this gives the row
\[
       \sum_i l_i v_i^\top\xi+v^\top\eta
                 \ \ge\ h-d+\sum_i l_i s_i.
\]
The norm comparison is still at \(p\). In particular no lower
bound for the original radius has been imposed on the tangent
norm at \(q\).

At \(q\) a displacement of tangent at least \(t\) in the direction
of \(A\) gives
\[
       |A|H-t F(A)\le |A|\sqrt{1-t^2}.
\]
This includes the steps with one or two known walls. The cleared
wall \(sq-A\) gives \(F(A)\le sH\). Keep the wall, pair and
closing-wall tests from the preceding section with the time term
multiplied by \(H\). For a new opposite use the same spherical
replacement and the complete finite and disjoint alternatives at
this vertex. If the incident attachments are ambiguous, one may
skip all the extra tests at that vertex. When an exterior
attachment is ambiguous use intervals containing every possible
lift. The [example check](example.hpp) verifies the substitution
and the recovered inequalities at eight actual vertices.

### Projecting one shadow onto its wall

Write \(c=U_i\cdot U_j\) at the present vertex. Let the projected
wall \(s q-W\) close axis \(i\) and miss axis \(j\), with
\(a=W\cdot U_i>s>b=W\cdot U_j\ge0\). Use the feasible
homogeneous point \(q-bU_j/s\). Project it off \(s q-W\).
The [one-wall projection](../compact_projection.md#releasing-two-directions)
checks the remaining inequalities and applies without maximality.
Putting \(D=s^2-b^2,\ w=a-cb\), the resulting point is proportional
to
\[
 sw q-D U_i-(ab-cs^2)U_j.
\]
Its squared norm is \(-D(w^2-D(1-c^2))\). Thus
\[
        swH\le D F(U_i)+(ab-cs^2)F(U_j)
                       +\sqrt{D(w^2-D(1-c^2))}.
\]
This form uses no unknown angle of the other opposite.

### A stronger row when the opposites differ

For two distinct closing walls use the two directions
\(V_i,V_j\), tangents \(r_i,r_j\) and vector \(y\) from the
[two-direction construction](../compact_projection.md#releasing-two-directions).
Let \(0<k\le U_i\cdot U_j\), \(R=|y|^2\), \(r=\max(r_i,r_j)\),
and set
\[
 u=\sqrt k,\qquad a=\sqrt{(1-k)/(1+k)},\qquad
 \gamma=\frac{F(U_i)+F(U_j)}{1+k}.
\]
Both \(V_i,V_j\) belong to the cone on \(U_i,U_j\), and \(y\)
lies between them. Its scalar products with the two outer generators
are therefore at most \(r\). The projection of the spatial
functional lies in that same outer cone by inverse positivity.
Its coefficients sum to at most \(\gamma\), so \(F(y)\le r\gamma\).

For \(R<1\), the smaller tangent is at least \((V_i\cdot V_j)/r\).
Resolving the other coordinate perpendicular to the direction of the
larger tangent gives
\[
 R\ge r^2+\frac{k^2(1-r^2)^2}{r^2(1-k^2)},\qquad
 1-R\le a^2\left(1-\left(\frac{r-u}{1-u}\right)^2\right).
\]
The latter follows from
\(r-k/r=(r-u)(1+u/r)\ge(r-u)(1+u)\).
Consequently the line \(H\le\sqrt{1-R}+r\gamma\) has intercept
at most \(a\). At \(\gamma=b\) its right side is at most
\(bu+\sqrt{a^2+b^2(1-u)^2}\).

For \(R>1\) use \(H\le\sqrt{1-1/R}+(r/R)\gamma\).
Since \(R\le2/(1+k)\), the intercept is at most
\(\sqrt{(1-k)/2}\le a\). At \(\gamma=b\) the right side is at
most one whenever \(b\le 1/(1+\sqrt{(1-k)/2})\).
Thus the following choice works in both cases,
\[
 b=\min\left\{
 \frac{1-a^2}{u+\sqrt{a^2u^2+(1-a^2)(1-u)^2}},
 \frac1{1+\sqrt{(1-k)/2}}\right\}.
\]
Interpolating on \(0\le\gamma\le b\), and using \(H\le1\)
above it, proves the [linear comparison](pair.hpp)
\[
 H\le a+(1-a)\gamma/b.
\]
The earlier [step comparison](endpoints.md#two-different-opposites)
can also be used. Its intercept is the same, so retain the smaller
of the two slopes.

### Completing several missing axes in the same LP

If the test of pairs leaves a possible alternative on every
remaining axis, the [joint check](unfold.hpp) can continue on the
same rows. Pick a removed axis on which every known wall necessarily
misses. Its opposite is new. Enumerate the complete spherical
replacement domain on that axis. In a disjoint chart intersect
the current interval with the union of the positive-root intervals
for each known wall. Keep the interval starting at zero for all
contacts above the cutoff. This uses the same
[quadratic bounds](coverage.md) as on the original axes. Merging
overlapping intervals or skipping a costly intersection can only
enlarge the domain.

Keep each candidate in turn and append the rows of this wall with
every earlier one. If the price leaves the candidate available, ask
for an opposite on a further axis missed by all the retained walls.
An undecided closing comparison permits skipping that axis, even
if a later refinement might force a different wall. Thus one actual
wall closing several axes never has to be paired with itself.
If every axis is already possibly closed, the comparison gives no
further exclusion. A surviving interval may be split at its midpoint
and tested on both closed children. A resource limit always leaves
the untested possibility available. Induction on the number of
missing axes and on the remaining interval splits proves this test
for any actual chamber.

## Pricing all the assigned lengths together

An edge can enter several angle or height comparisons. Using one
length per occurrence would allow them to choose incompatible
values. We use a small [endpoint LP](end_program.hpp) to eliminate
the common variables while keeping the rows in the original heights.

Let \(r_i=\operatorname{sech} L_i,\ t_i=\tanh L_i\), where \(L_i\)
is an assigned edge length. Write \(X_i\) for the old forward
height, \(Y_i\) for the reverse height and \(H_i=F(q_i)\) for
the height of its far end. All lie in \([0,1]\). We include
both directions of the change of coordinates,
\[
  X_i=t_i-r_iY_i,\quad H_i=r_i+t_iY_i,\qquad
  t_iX_i+r_i H_i=1,\quad t_i H_i-r_i X_i=Y_i .
\]
Here \(H_i\le1\) by maximality at \(p\) and \(0\le Y_i\le X_i\)
by positivity of the incident wall heights and the first two
equations. Also \(H_i\ge r_i\). Put \(a_i=t_i/(1+r_i)\).
Then
\[
 X_i+Y_i=a_i(1+H_i),\qquad 1-H_i=a_i(X_i-Y_i).
\]
Upper and lower bounds on \(a_i\) give linear inequalities
since both multipliers are nonnegative.

On a rectangle use the two products of differences from like
endpoints for lower supports of a product, and from opposite
endpoints for upper supports. When a product has \(t_i\) as
a factor, its coefficient in these supports is an endpoint of a
nonnegative variable. Replace \(t_i=\sqrt{1-r_i^2}\) by a lower
chord or upper tangent accordingly. Finally the two directions
give \(X_i^2+H_i^2=1+Y_i^2\). Bound the squares on one side
above by chords and those on the other side below by tangents.
Either orientation supplies a linear row.

### Keeping the contact with the same lengths

Write each actual unit opposite as
\[
 w_i=\frac{k_i}{r_i}(t_i p-U_i)-V_i,\qquad
 k_i^2=1-q_i,\qquad F(w_i)=k_i Y_i-F(V_i).
\]
Here \(V_i\) is the retained spatial part in the disjoint chart.
For a pair let \(s=F(w_i)+F(w_j)\) and \(g=-w_i\cdot w_j\).
The [two-length identity](joint.hpp) reads
\[
 t_it_j=K+A r_i+B r_j+
           (P+g/(k_i k_j))r_i r_j,
 \qquad K=U_i\cdot U_j ,
\]
where \(A=V_i\cdot U_j/k_i,\ B=V_j\cdot U_i/k_j\) and
\(P=V_i\cdot V_j/(k_i k_j)\).

For disjoint walls the two feet give
\[
 s\le 2\sqrt{(g-1)/(g+1)},\qquad g\ge (4+s^2)/(4-s^2).
\]
The last function is convex for \(0\le s<2\). Take a tangent
\(a+bs\). If a meeting is also possible with \(g\ge g_0\), let
\(R\) bound the norm of the functional on the span of the two
meeting normals. Then \(s\le R\sqrt{2(1-g_0)}\). Lowering the
intercept to at most \(g_0-bR\sqrt{2(1-g_0)}\) makes the price
valid in both cases. For a certain meeting we also have
\(g\le1-s^2/(2R^2)\), so its tangents are upper bounds. One may
take \(R=1\), or use the established two-wall bounds when applicable.

After substitution, the only triple product is \(s z\), with
\(z=r_i r_j\). For \(0\le s\le C\), \(l\le z\le u\) use
\[
                 sz\ge ls,\qquad sz\ge Cz+us-Cu.
\]
Both substitutions give the required side because the slope of a
lower contact price is nonnegative and that of an upper price is
nonpositive. Use the corresponding rectangle bounds on the remaining
multiple of \(z\). The left side \(t_i t_j\) is bounded above by
a tangent in \(r_i,r_j\) by joint concavity, and below by the
rectangle bounds in \(t_i,t_j\) followed by their lower chords.
This gives rows involving the two \(r\)'s and two \(Y\)'s.

### Corners reached by several replacements

A known old normal still has its original height. If an incident
normal at \(q\) is the scaled opposite from a disjoint opening,
substitute \(k_iY_i-F(V_i)\) for its unit height. Apply this
substitution in the [vertex comparison](shift.hpp)
\[
           bF(q)-\sum_l u_l F(d_l)+P^\top\xi\le c,\qquad
 F(q)=\left(1+\sum_l m_l F(d_l)\right)/\tau .
\]
Since every incident height is nonnegative, take a lower endpoint
of \(bm_l/\tau-u_l\) first. This gives a row coupling the reverse
heights of the actual replacements. Each finite replacement has
its old affine expression in \(\xi\), and its form can be used if
the corresponding reverse variable is absent as well.

### Eliminating the auxiliary variables exactly

The [price routine](path_prices.hpp) writes every row as
\[
                   B y\le h-v^\top\xi
\]
with \(y\) the list of additional coordinates in \([0,1]\).
For a proposed vector of old heights it pivots a tableau with
one common slack to choose nonnegative multipliers. It keeps
only the resulting integers. Write \(B_*, h_*, v_*\) for the
integer weighted sums of the original rows. The inequality
passed to the outer comparison is
\[
       -v_*^\top \xi\ \ge\ \sum_j\min(0,B_{*j})-h_* .
\]
Indeed \(\sum_j \min(0,B_{*j})\le B_*y\) on the unit box.
This includes the full residual of every auxiliary column.
An unsuccessful pivot search can omit a price. A numerical
tableau status never excludes a case.

With weights at most \(2^{44}\), at most \(6000\) rows of at most
four auxiliary coefficients, and stored entries of magnitude at
most \(4096\,2^{36}\), the sums fit signed 128-bit arithmetic.
One common power of two scales the resulting row, with coefficients
rounded up and its right side down. The [regression](example.hpp)
checks a coupled price with two unknowns, the endpoint equations in
the example, and the contact rows on finite and disjoint test pairs.

## Choosing one centre near a diameter endpoint

The original rank, distance and height inequalities hold for any
strictly interior centre. The [parent LP](../compact_distances.md)
and the [wall extension](linear_program.md) give, respectively,
\(b=9/10\) for \(n=9\) and \(b=19/20\) for \(n=10\). Thus the maximum
distance \(R(z)\) from \(z\) to a vertex satisfies
\(\tanh^2 R(z)\ge b\). Continuity extends this inequality to the
closed chamber.

For a diameter \(\Delta\), the following elementary form of Jung's
inequality gives
\[
   \cosh\Delta \ \ge\ \frac{(n+1)/(1-b)-1}{n}.
\]
Indeed, take a smallest ball containing the vertices. A minimum
exists by compactness of closed bounded balls. Its centre \(c\)
belongs to the chamber, since projection onto the chamber would
otherwise strictly decrease every vertex distance by the hyperbolic
cosine law. At the farthest vertices write
\(p_i=\cosh R\,c+\sinh R\,u_i\), with \(R=R(c)\) and \(u_i\) unit
tangents. Their convex hull in the tangent space contains zero.
Otherwise moving a little in a strictly separating direction decreases
all active distances by the first variation formula, and the remaining
finite list stays strictly below the old maximum. By eliminating
affine dependencies choose at most \(n+1\) of them with positive
weights summing to one and \(\sum_i\lambda_i u_i=0\).
Taking the Lorentz square of their weighted sum gives
\[
  \frac1{1-b}\le\cosh^2R=\sum_{i,j}\lambda_i\lambda_j
  \cosh d(p_i,p_j)\le
  \cosh\Delta-(\cosh\Delta-1)\sum_i\lambda_i^2 .
\]
Now \(\sum_i\lambda_i^2\ge1/(n+1)\), as required.

The resulting lower bounds on \(\cosh\Delta\) are \(11\) and
\(219/10\). The corresponding bounds on \(\tanh^2\Delta\) are
\(120/121\) and \(47861/47961\). An endpoint of a diameter can be
taken at a vertex since distance is convex along segments. Choose
one interior point \(z\) sufficiently close to the other endpoint.
Then \(E=\tanh^2 R(z)\) exceeds \(9917/10000\) or \(9979/10000\)
respectively. Fix this \(z\) and one farthest vertex for the entire
lift. No uniqueness of the diameter or farthest vertex is needed.

In a run with `near=1` this is an **ambient** floor for the
selected centre. Earlier comparisons valid for every centre still
apply. In particular, if a projection onto an incident Coxeter face
has energy below \(e\), the energy removed in the orthogonal
complement exceeds the ambient floor minus \(e\). The projection
does not itself inherit the diameter estimate. A separate face
floor can only come from a proved comparison on a containing
domain with the same projection. The scope checker permits this
choice of centre only for the ambient target \(E\ge1\).

## Using the two circle equations before bounding their product

Here is a shorter way to eliminate two disjoint opening lengths. Use
the [same variables](#keeping-the-contact-with-the-same-lengths) and
put \(r=r_i,\ s=r_j,\ T(r)=\sqrt{1-r^2}\). For a lower contact bound
the equation requires
\[
  K+A r+B s+g r s\le T(r)T(s).
\]
Here \(g\) is the entire mixed coefficient, including both the
retained part and the contact bound divided by \(k_i k_j\).
Put \(c=\max(-1,\min(1,g))\). For any \(\lambda>0\),
\[
 T(r)T(s)-c r s\le
 \tfrac12\big(\lambda(1-r^2)+(1-s^2)/\lambda\big)-c r s .
\]
This follows by squaring \(\sqrt\lambda\,T(r)-T(s)/\sqrt\lambda\).
The right side is concave since the matrix with diagonal
\(\lambda,1/\lambda\) and off-diagonal \(c\) is positive semidefinite.
Its tangent at \((m,q)\) is an upper bound. Choose
\(\lambda=T(q)/T(m)\) for equality there. Only \((g-c)rs\) is left
for the product bounds on the rectangle. The [implementation](joint.hpp)
omits tangents too close to the end of the quadrant.

For an upper contact bound reverse the initial inequality. Replace
\(T(r)\) and \(T(s)\) by their lower chords, both nonnegative. Expand
the product and combine the two coefficients of \(rs\) before using
the two upper bounds for the resulting term. These operations leave
linear inequalities in \(r,s\). They also work with the additional
affine terms in the [endpoint comparison](end_program.hpp).

One length can be eliminated by a tangent to the half-angle
comparison. We have \(X_i\ge J(r)=\sqrt{(1-r)/(1+r)}\). Choose
\(0<m\le1/2\), and put \(\gamma=(1+m)T(m)\). For \(0\le r\le u\le1\),
\[
 r+\gamma X_i\ge\min\{m+1-m^2,\ u+\gamma J(u)\}.
\]
Indeed the derivative of \(r+\gamma J(r)\) is
\(1-\gamma/((1+r)T(r))\). The denominator increases to \(r=1/2\)
and then decreases. Hence the only possible interior minimum is at
\(m\), and the function is nonincreasing from zero up to \(m\).
The value at \(m\) equals the first term of the displayed minimum.
At \(u=1\) take the limit. The [local check](example.hpp) tests
the projections on pairs with finite and disjoint contacts, and
the same lengths before and after the LP elimination.

## Unit walls on the face perpendicular to the pair of label seven

Recall the [triangle at the original vertex](#a-face-cut-out-by-the-pair-with-label-seven).
Every wall of the seven-dimensional face has its original ambient
unit normal, perpendicular to both removed normals. Indeed a nonzero
contact costs at least \(1/(4\sin^2(\pi/7))>1\) in the Schur complement.
This applies at every vertex and to every new side of this face. Hence
we can use the ambient wall bound \(11/20\), the
[simple bond estimate](simple_pair.md) \(49/80\) and the ambient
two-wall estimate \(1-4/5\) on a multiple bond. The latter uses the
seven-dimensional ridge of the **ambient** polytope obtained by
intersecting the two walls. No estimate for the five-dimensional
intersection in the projected chamber is required. In the logs,
`VERTICAL UNITS` indicates these inherited bounds. The ordinary
seven-dimensional comparison alone carries no such hypotheses.

There is a useful extra inequality that eliminates both removed
coordinates. Write \(b=1/(4\sin^2(\pi/7))\), \(\lambda=\sqrt{b-1}\)
and \(d=\lambda p-\sqrt b\,U\) for the triangular wall. If \(X\)
is the visible part of the original spatial vector and \(\eta\)
the orthogonal part, then \(|X|^2+|\eta|^2<1\). We have
\[
 F(d)>\lambda-\sqrt{b(1-B)},\qquad
 F(d)>\lambda+w\cdot X-\sqrt{b+|w|^2}.
\]
Here \(B\le |X|^2\) is the established face floor, at least \(4/5\),
and \(w\) can be any vector in the visible space. The first inequality
uses \(\eta\cdot U\le|\eta|\). The second is Cauchy applied to the
two orthogonal parts with test vector \((w,\sqrt b\,U)\).

For any unit visible wall \(W=(s p-v)/z\) we know the product
\(g=-d\cdot W=\lambda s/z\). Use the two-wall estimate if they
meet and the two feet if \(g>1\). Either way we obtain
\(F(W)+a F(d)\le C\) for chosen \(a\ge0\), taking the largest
allowance over the whole product interval. Substitution of the
second inequality gives
\[
   (v-za w)\cdot X\ge s-z\big(C-a\lambda+a\sqrt{b+|w|^2}\big).
\]
The [shadow calculation](wall.hpp) can take the visible direction
from a trial LP solution. Its norm and all the coefficients are
bounded again before the row is used. The first inequality can
exclude an entire contact interval without a direction. The
[checks](example.hpp) include both kinds of product and reject a
label forty contact because the allowed sum of heights would be
smaller than the triangular wall's height alone.

## Exact optimization over two orthogonal blocks

One norm comparison covers both directions of the passage to a
face. Let \(x=x_0+x_1\) be the orthogonal decomposition into the
visible and removed spaces. Suppose \(|x|^2\le e\) and
\(l\le|x_0|^2\le h\), with \(0\le l\le h\le e\). For a price
\(a=a_0+a_1\) write \(T\ge|a_0|^2,\ S\ge|a_1|^2\). The inequality
\(a\cdot x\ge r\) requires
\[
 r\le\max_{l\le u\le h}\big(\sqrt{Tu}+\sqrt{S(e-u)}\big).
\]
The expression is concave in \(u\). If \(T+S>0\) it is largest
at \(eT/(T+S)\) clipped to the stated interval, by differentiation
or Cauchy. If both are zero its maximum is zero. For an upper
bound \(|x_1|^2\le c\) alone, fill the two squared lengths up to
\(e\) by increasing the visible length. This gives the same
formula with \(l=e-c,\ h=e\).

In the [ambient comparison](budgets.hpp) with removed normals
indexed by \(D\), the Gram matrix of the removed parts is
\(G_{:D}G_{DD}^{-1}G_{D:}\). Subtraction from \(G\) gives the
visible Gram. In the [face comparison](unfold.hpp) the two blocks
already have separate Gram matrices. In each case the search
proposes nonnegative integer multipliers. The check adds the
original rows, rounds price coefficients up and the right side
down, and bounds both squared norms upwards. This rounding is
valid since every coordinate of the two height vectors is
nonnegative.

The [integer calculation](block_price.hpp) uses units \(10^{-4}\)
for squared lengths and \(2^{-36}\) for Gram entries. If the
unconstrained maximum is outside the interval, it rounds the
two scaled square roots upwards by comparing their integer squares.
It requires strict separation for this test. All summed coefficients
used here have magnitude at most \(2^{32}\), on at most twelve
indices. Even allowing Gram entries twice the unit in absolute
value, each weighted norm sum has magnitude at most
\(144\cdot 2^{64}\cdot 2^{37}\). A square-root argument is used
only below \(2^{122}\). A trial metric can be changed or omitted
without weakening the test for a claimed exclusion. A failure
to obtain a separating price leaves the alternative available.

If the ambient floor \(p_0\) exceeds the visible ceiling \(h\),
the removed part has length at least \(m=\sqrt{p_0-h}\).
With removed inverse Gram \(C\) and heights \(\eta_i\), put
\(d_i=\sqrt{C_{ii}}\). The triangle inequality and positivity
in the dual expansion give
\[
 \sum_j d_j\eta_j\ge m,\qquad
 \sum_j C_{ij}\eta_j\ge m\min_j C_{ij}/d_j .
\]
These are linear rows before the price calculation. A visible
lower bound can come from the uniform estimate in its dimension
or from a previous estimate on the same incident type over a
containing region. The scope checker records which was used.

## The next side of a polygon

Release two directions \(i,j\) at \(p\), and let \(S\) be the
other old normals. Suppose the two edges end on different walls
\(a,d\), respectively. At \(q\), the endpoint on \(a\), follow
the polygon along \(a\). Its next side has one of two descriptions.

* The next wall is \(d\). The fourth vertex lies on \(a,d\).
* The next wall \(e\) misses the original side on \(w=n_i\).

Indeed the side on \(w\) already has its two endpoints, on \(n_j\)
and on \(d\). Any intersection of \(e,w\) after clearing \(S\)
would give an actual vertex on this side. To see this, project an
interior point off the spherical set \(S,e,w\). All the remaining
wall inequalities hold by inverse positivity and acuteness. A
parallel pair would give a feasible ideal point. This also explains
why the test requires the actual wall \(d\) and allows it to be the
next side.

Here is a lower bound on the next edge length in the second case.
Use the Lorentz space perpendicular to \(S\), put primes on projected
normals, write \(z=|w'|\), and let \(m=a'/|a'|\). Use \(U\) for the
unit dual at \(q\) pointing out along this direction, so that \(-U\)
is the forward tangent. Put \(s=-q\cdot w\), \(A=-U\cdot w\). Both
are nonnegative since \(w\) is an exterior wall at \(q\). If the
tangent of the next length is \(t\), then
\[
 e'=L(tq-U)-c m,\qquad
 L>0,\quad c\ge0,\quad \sigma=e'^2=L^2(1-t^2)+c^2>0 .
\]
The coefficient \(c=-e'\cdot m\) is nonnegative by acuteness.
Disjointness gives
\[
 L(st-A)\ge -w'\cdot e'\ge z\sqrt{\sigma+\delta}.
\]
Here zero always works for \(\delta\). If \(w\) has a bond to \(S\),
we can take \(1/64\) by the [Schur complement estimate](projection_gap.hpp)
on adding \(e\) to \(S,w\). The isolated disjoint pair exception
does not apply. Since \(\sigma\le1\),
\[
 st\ge A+Z\sqrt{1-t^2},\qquad Z=z\sqrt{1+\delta}.
\]
For \(s>A\) the lower bound is
\[
 t\ge\frac{sA+Z\sqrt{s^2+Z^2-A^2}}{s^2+Z^2}.
\]
When \(s\le A\) this alternative is impossible. In the first case,
use the endpoint given by \(d\), whenever it might close that
direction. Take the lesser of the two bounds. This uses no angle
spectrum for the polygon.

There is a second use of the same inequality in the
[table of possible lengths](steps.hpp). For a new wall \(e\)
different from the known exterior walls, put \(M=G_S^{-1}\),
\(b=-e\cdot S,\ u=-w\cdot S\), with the products taken entrywise.
The original contact obeys
\[
     -w\cdot e\ \ge\
           z\sqrt{1-b^\top M b+\delta}-u^\top M b.
\]
A positive contact on either \(b\) or \(u\) excludes the isolated
pair exception. Round this lower bound up in the **original** contact
spectrum, retaining the interval of all unbounded labels. This test
can reject a finite opening or shorten the interval for a disjoint
one. A finite opening with squared time below \(1/64\) is impossible
by the same Schur complement estimate. In a spherical deletion the
positive pivot is at least \(1/256\) except for the isolated pair
with high label. The table preserves this exception.

### A price for a perpendicular closing wall

At any vertex \(q\) with \(H=F(q)\le1\), put \(Y=F(U)\).
A feasible step of tangent \(t\) gives
\(H\le\sqrt{1-t^2}+tY\). If its closing wall is perpendicular to
all the retained normals, its unit normal is
\((tq-U)/\sqrt{1-t^2}\). A height bound \(h\) on this wall gives
\[
       Y\ge tH-h\sqrt{1-t^2}.
\]
Let \(a=(t-h\sqrt{1-t^2})_+\) and \(v=2a/(1+a^2)\). Then
\(H-vY\le\sqrt{1-v^2}\). For \(a>0\), use \(1-vt\ge0\) and
\(H\le1\) to bound the left side by \(1-va\). This is the stated
square root. The case \(a=0\) is immediate. The same bound works
at a smaller nonnegative parameter by concavity of the upper
semicircle, so one may use lower bounds on \(t\) and take the
minimum over all possible exits.

The [implementation](opposite_side.hpp) uses \(v\) solely for this
linear price. The physical edge length used by other constraints
remains separate. The [regression](example.hpp) checks all directed
edges at 41 actual vertices, then repeats the eight neighbours with
the original ordering of the normals. It removes the actual closing
wall in the length tests and bounds its height in the example by
direct evaluation. The dimension-nine and dimension-ten estimates
for wall heights are never assumed on the example.

### A closing wall with other contacts

Let \(R\) be the far endpoint of this step. Write \(e\) for its
closing unit wall, let \(T\) be the retained normals and put
\(b=-e\cdot T\), \(K=1-b^\top G_T^{-1}b\). Then
\[
 V=\frac{tq-U}{\sqrt{1-t^2}}
   =\frac{e+T G_T^{-1}b}{\sqrt K}
\]
is tangent at \(R\). Here the columns of \(T\) are the normals.
The numerator on the right is the projection of \(e\) off \(T\),
which has positive square since \(e,T\) are incident at \(R\).
The tangent part of the functional there has norm less than
\(F(R)\le1\). In particular, an upper bound \(h\) for its component
on the unit wall \(e\) gives
\[
 F(V)\le c h+\sqrt{(1-c^2)(1-h^2)},\qquad c=\sqrt K,\quad h<c.
\]
For \(h\ge c\) use one. Indeed \(V\cdot e=c\). Decompose the
functional parallel and perpendicular to \(e\), and use Cauchy on
the perpendicular part. The bound decreases with \(c\) and increases
with \(h\) in the displayed range.

For a retained normal \(a\) with \(-a\cdot e=u>0\), project on
the whole pair \(a,e\). Now \(V\) projects with length
\(c=\sqrt{K/(1-u^2)}\), since \(V\cdot a=0\). Use the same estimate
with the projection bound on the pair, from the
[simple-bond argument](simple_pair.md) or the Coxeter ridge.
There is a separate use of the pair estimate for a finite opening
with the dropped normal \(m\). Although \(m\) is absent at \(R\),
the pair \(e,m\) has a ridge when \(-e\cdot m=\mu<1\).
If \(\mu\) corresponds to label at least four and the pair projection
has norm at most \(d\), then
\[
             F(e)\le F(e)+\mu F(m)\le d\sqrt{1-\mu^2}.
\]
This smaller single-wall bound may be used in the first cap.
Only scopes admitting the corresponding unit wall and pair estimates
use them. In particular the eight-dimensional example uses the
measured single height alone. The bound on \(F(V)\) takes the
place of \(h\) in the perpendicular price since
\(F(V)=(tH-Y)/\sqrt{1-t^2}\).

## Simultaneous changes of the incident walls

Suppose several closing walls have already been assigned. Substitute
one for each of several distinct old walls on the corresponding
directions. Let \(M\) be the Gram matrix of the resulting \(n\)
unit normals \(m_a\), and \(s_a=-p\cdot m_a\). Use a set only if
positive pivots certify \(M>0\). Put
\[
 \lambda=M^{-1}s,\qquad
 c^2=1+s^\top\lambda,\qquad
 q=(p+\textstyle\sum_a\lambda_a m_a)/c .
\]
All coefficients are nonnegative. The selected products vanish,
every omitted product is nonpositive by acuteness, and \(q\) lies
on the future sheet since \(p\cdot q=-c\). This is an actual vertex,
so it supplies the single linear inequality
\[
                         \sum_a\lambda_aF(m_a)\le c-1.
\]
It also supplies [all the edge comparisons at a second
vertex](endpoints.md). In particular this procedure uses no
assumption that a collection of pairwise intersecting walls has a
common point. The [checker](shift.hpp) can impose the inequality
as soon as the selected walls are available. Subsets skipped for
speed add no conditions.

### An edge whose endpoints are known

A candidate new closing wall at \(q\) must miss every edge at \(p\)
for which its opposite is among the known walls. Indeed the edge
has just two endpoints, and simplicity leaves no room for a new
wall at either one. For an edge indexed by \(h\), let \(S\) be all
the old normals except \(n_h\), and let \(b\) record the negative
products with \(S\) of the proposed wall of length \(z\).
Necessarily
\[
                         b^\top G_S^{-1}b\ge z^2.
\]
If the inequality failed, \(S\) together with the candidate would
be spherical. The projection argument above would give a new vertex
on the edge. The weak inequality suffices. The same argument rejects
a new wall closing a direction at \(q\) already filled by a different
exterior wall. Previously known walls are tested separately as
possible closings, including the possibility of returning to \(p\).

For a disjoint opening at \(q\), set \(z=y\) in the reciprocal
parametrization. As \(y\) increases, all **unit** products in this
test are nonincreasing as long as they are nonnegative. A normal
retained at \(q\) gives a constant or \(1/y-\rho\). An exterior
normal gives a positive constant times
\[
              \frac{s\sqrt{d-Ky^2}-P}{y}-L
\]
with \(s,P,L\ge0\). Here \(d\) is the corresponding inverse diagonal
and \(L\) is the product with the residual in the retained span,
nonnegative by inverse positivity. On the relevant range the
numerator is nonnegative and nonincreasing. Since \(G_S^{-1}\)
is entrywise nonnegative, failure at a trial value discards the
larger parameters. [The interval test](steps.hpp) keeps a larger
set if it cannot decide, and imposes no such test when old normals
have been withheld. On projected chambers a finite opening can
also be checked against the original contact spectrum using every
permitted attachment.

## Upper estimates in orthogonal coordinates

There is another way to retain a previously established lower bound
\(E\ge b\) in a linear program. Put \(f_i=F(n_i)\),
\(u_i=\sqrt{C_{ii}}X_i=(Cf)_i\) and \(C=G^{-1}\).
Successively delete the nodes in any order. On deleting \(i\)
from a nonempty set \(S\), write \(M=G_{SS}^{-1}\). The drop in
\(f_S^\top M f_S\) is \(Z^2\), where
\[
 Z=\frac{(M f_S)_i}{\sqrt{M_{ii}}},\qquad
 M f_S=u_S+M G_{S,\bar S}u_{\bar S}.
\]
The first identity is the block inverse formula and the second
is \(Gu=f\). Intersect the resulting two interval enclosures of
\(Z\) with \([0,1]\). This is valid by inverse positivity and
\(Z^2\le E<1\). For each such interval \([l,r]\), use
\(Z^2\le(l+r)Z-lr\). The squares telescope, giving one linear
inequality per order,
\[
                    \sum (l+r)Z\ \ge\ b+\sum lr .
\]
The [implementation](secants.hpp) uses the same old heights in
every term. Its regression checks both narrow and wide input
intervals with the measured energy floor of the example.

## When the known vertices fill a face

Choose a set \(J\) of directions at \(p\) with assigned closing
walls and put \(S=\{n_i:i\notin J\}\). Partition \(J\) into
classes according to the closing wall. A choice in each class is
either to do nothing or to substitute its closing wall for one
member of that class.

Suppose every one of the resulting sets of \(n\) normals is
spherical. Then we know **all** the vertices of the face on \(S\).
Indeed the preceding projection produces one vertex per choice.
The vertices are distinct by simplicity. Two choices differing
in a single class have \(n-1\) common walls, so they give adjacent
vertices. Each vertex already has \(\lvert J\rvert\) such neighbours
in the face. These account for every edge there by simplicity,
and the graph of a convex polytope is connected. In particular a
common closing wall on two axes gives a triangle. Distinct closing
walls with all four choices spherical give a quadrilateral.

A wall \(w\) outside the old and chosen walls therefore satisfies
\[
       b^\top G_S^{-1}b\ge w^2,\qquad b=-w\cdot S .
\]
Otherwise it would define a spherical extension of \(S\) and
would contain a vertex of the face, by the same projection and
compactness. This contradicts the known complete list of incident
walls there. This applies both to other assigned walls at \(p\)
and to new walls at a second vertex. The monotonicity argument
for the reciprocal parameter works on this smaller retained set
as well.

The [face test](shift.hpp) first tests all proper subsets of \(J\).
This leaves only the substitution at every index to check if the
classes are singletons. If two choices have the same closing wall
there is no substitution using all indices and the proper subsets
suffice. To check the last case project the new normals off \(S\)
and require positive pivots on the remaining Gram matrix. A size
limit skips the larger faces entirely. The [example](example.hpp)
tests all subsets through dimension four, including the cases of
one closing wall for several directions.

### Finite contacts at a second vertex

A trial opening that meets every incident wall at \(q\) gives an
induced diagram on those \(n\) walls and the new wall. Apply the
same [forbidden configurations](affine.hpp) as for the original
openings. In detail, any induced subsystem of only simple bonds
and right angles must be spherical. Otherwise a minimal nonspherical
subsystem in this compact chamber is a Lannér diagram with only
simple bonds, impossible by the Lannér list. An induced
\(6,3\) path, a path with end labels \(4,4\) and simple bonds
between, a simple fork with the opposite arm ending in label four,
and the path \(3,4,3,3\) are affine. In the fork the last two
branches are simple leaves. One can see the zero pivots by eliminating
from the end at label four. A diagonal of \(1/2\) propagates along
each simple edge. At a second four or two simple leaves the last
pivot is zero. On the path \(3,4,3,3\) the successive pivots from
the first end are \(1,3/4,1/3,1/4,0\). All these subsystems
are forbidden since the positive null vector of an affine subsystem
would give a feasible ideal point.

The [length table](steps.hpp) uses only forced bonds for these
tests. A heavy label whose exact value is unknown records adjacency
without invoking a test requiring a specific heavy label. Ambiguity
in the presence of a bond disables the test. The table key includes
the incident Gram intervals as well as the inverse.

## Using all three corners of the triangle

In the [pair of label seven](#the-pair-with-label-seven) let
\(N_0,N_1\) be the two removed normals, \(\Omega_i\) their duals,
\(c=\cos(\pi/7)\), \(A=1/(1-c^2)\). Interchange the normals if
needed so that the third wall is
\[
       T=s_0 p-\tfrac12\Omega_0,\qquad s_0=\sqrt{A/4-1}.
\]
The seven visible normals at \(p\) and all the facet normals of the
seven-dimensional chamber are perpendicular to both \(N_i\).
Write \(X,y\) for the visible and removed parts of the original
functional, \(R=|y|\). We use the two upper bounds
\[
 R\le1/\sqrt5,\qquad
 R\le(1-X_0\cdot X)/\sqrt{1-|X_0|^2}\quad (|X_0|<1).
\]
These follow from the seven-dimensional estimate and Cauchy. The
second holds for every choice of the trial vector \(X_0\), including
an approximate output of a linear program.

### Looking along the pair at a visible vertex

At any known vertex \(q\) of the seven-dimensional chamber the
removed normals are unchanged. We seek an inequality
\[
                   F(q)\le\sqrt{1-t^2}+tR .
\]
It suffices to find a feasible step of tangent at least \(t\)
in the removed plane. The inequality also holds for a smaller
\(t\), by concavity and \(F(q)\le1\).

Take \(t_0=973/1000\). Distinct closing walls allow this step
because \(2c/(1+c)>t_0^2\). For a common wall \(e\) let \(a\ge b\)
be the two contact magnitudes, with \(a>0\). Both are finite.
Let \(\beta\) be the contacts on the visible incident normals
\(m_i\), with inverse Gram \(M\), and \(Q=\beta^\top M\beta\).
Up to the order of the removed normals put
\[
 W=a\Omega_0+b\Omega_1,\quad
 L^2=A(b+ca)^2,\quad B=|W|^2=L^2+a^2,\qquad
 e=sq-W-\sum_i(M\beta)_i m_i,\quad s^2=B-1+Q .
\]
The longer step has tangent \(s/L\). For this to be below \(t_0\)
we must have
\[
               Q<1-a^2-(1-t_0^2)L^2 .
\]
At \(a=\cos(\pi/8), b=0\) the right hand side is already
negative and it decreases with both contacts. Thus it suffices
to use labels 2 through 7. Since \(Q<3/4\), each positive
visible contact has label at most five. At most two are positive,
and if two are positive both have label three. This follows from
inverse positivity and \(M_{ii}\ge1\).

For \(p=\tau q-\sum_i\lambda_i m_i\) the old time of \(e\) is
\(s_p=\tau s-\lambda^\top\beta>0\). Test
\(s_0s_p-A(a+cb)/2\), and its version with \(a,b\) interchanged,
against the spectrum. Allow the value \(-1\) for \(e=T\).
Otherwise \(e\) misses both old edges since \(T\) already closes
them, giving \(s_p^2\ge B-b^2\). Also require the correct contact
with every known exterior visible wall at \(q\). In scaled
coordinates \(w=(s_w q-\sum_i v_{w,i}m_i)/z_w\) this contact is
\((s s_w-\beta^\top v_w)/z_w\).

If \(\beta=0\) and \(a\) has label at least four, the ambient
two-wall bound gives \(F(e)+aF(N)\le D=\sqrt{(1-a^2)/5}\)
for the corresponding normal \(N\). Since \(|W-aN|=L\), we have
\(sF(q)\le D+LR\). Thus we can also use any price \(v\le t_0\)
satisfying
\[
       D+LR\le s(\sqrt{1-v^2}+vR)
                 \quad\text{at }R=0,\ 1/\sqrt5 .
\]
Linearity gives the whole interval. This is a height estimate
and makes no assertion that a longer step exists. Take the
minimum valid price over all alternatives, including \(t_0\).
The [implementation](shift.hpp) can lower the trial threshold
as soon as it has a smaller price.

### Looking along the visible directions at the other two vertices

At \(r=r_h\), where \(N_h\) is replaced by \(T\), all seven
visible normals and unit duals \(U_i\) are unchanged. Put
\(a=-N_h\cdot T,\ b=-N_{1-h}\cdot T\), so that one is \(1/2\)
and the other is zero. Write
\[
 M=\frac1{1-b^2}\begin{pmatrix}1&b\\ b&1\end{pmatrix},\qquad
 (V,Z)^\top=M(a,c)^\top,\qquad w=\sqrt{aV+cZ-1}.
\]
Here \(w=-r\cdot N_h\). With \(S=\sqrt A\,w\) and
\(C=\sqrt{1+S^2}\) we have
\(p=Cr-S(T+bN_{1-h})/\sqrt{1-b^2}\).
In particular \(F(r)\ge C-SR\). Every lower bound \(t\) on
the step at \(r\) along \(-U_i\) gives the linear tests
\[
             C-SR\le\sqrt{1-t^2}+t X\cdot U_i
\]
using either of the two upper bounds on \(R\).

Let \(G\) be the visible Gram, \(P=G^{-1}\), and let
\(W=(s_W p-\sum_j v_{W,j}m_j)/z_W\) close this axis at \(p\).
At \(r\) the scaled time is \(C s_W\) and the axial coefficient
is \(B_W=v_{W,i}/\sqrt{P_{ii}}\). If \(C s_W<B_W\), the same
wall closes the new axis at tangent \(C s_W/B_W\).
Otherwise we have the [shadow](endpoints.md) \(B_W/(C s_W)\).
In case of uncertainty take the weaker result over both branches.

To raise the latter bound consider a new closing wall \(e\) at
\(r\). Its contacts \(g,j\) on \(T,N_{1-h}\) are finite. Its
contact \(d\) on \(N_h\) can also be disjoint. The case \(d=j=0\)
would make \(e\) perpendicular to both old normals. Together
with the six retained visible walls and the old pair it would
then be spherical and hence give the already assigned \(W\).
In all remaining cases set
\[
 s=-r\cdot e=(d+Vg+Zj)/w,\qquad
 D=S(g+bj)/\sqrt{1-b^2},\qquad -p\cdot e=Cs-D.
\]
For visible retained contacts \(\beta\) extended by zero at \(i\)
put
\[
 K=1-(g,j)M(g,j)^\top-\beta_{-i}^\top G_{-i}^{-1}\beta_{-i}>0,
 \qquad \rho=(P\beta)_i/P_{ii},\qquad L=\sqrt{s^2+K}.
\]
Then \(L\) is the axial coefficient, the dropped visible contact
is \(\mu=L/\sqrt{P_{ii}}-\rho\), and the step tangent is \(s/L\).
Use all [spherical deletion patterns](steps.hpp) before filtering
the visible opening levels. For a price below \(t_0=985/1000\)
we need \(s\le t_0\sqrt{K/(1-t_0^2)}\). At a label cutoff \(m\)
the last contact interval for \(g,j\) goes from
\(\cos(\pi/(m+1))\) to one. For \(d\) extend the corresponding
time interval up to the bound just proved. This covers all
larger labels and all disjoint products. Intersect the range of
\(\mu\) with the full spectrum, using monotonicity in \(s\).

Every assigned original visible wall \(W'\), including \(W\),
imposes a further spectral test. Omitting primes on the right,
the scaled contact with \(e\) is
\[
  A_W s-B_W\sqrt{s^2+K}-H_W,\qquad
  A_W=C s_W,\quad
  H_W=D s_W+\beta^\top v_W-\rho v_{W,i}.
\]
The final difference in \(H_W\) is nonnegative by the retained
inverse Gram identity. Nonnegativity requires \(A_W>B_W\),
and then the expression is increasing. If the scaled contact
must be at least \(u\), put \(J=H_W+u\) and solve to obtain
\[
 s\ge
 \frac{A_W J+B_W\sqrt{J^2+(A_W^2-B_W^2)K}}
      {A_W^2-B_W^2}.
\]
For intervals, first relax the inequality using an upper endpoint
of \(A_W\) and lower endpoints of \(B_W,J,K\). The
[calculation](triangle_ends.hpp) reverts to the shadow alone
whenever a list or work limit prevents complete testing.

The [controls](example.hpp) retain the original triangle, check
the twenty contact shapes, and use both other corners with the
visible Gram from each eight-dimensional regression. The extra
orthogonal pair in these algebraic tests is formal. The tests
check the supporting rows and include returning and disjoint
contacts without postulating a ten-dimensional example.

## A lower norm bound and products of slack variables

A lower bound is harder to keep in a convex problem than an upper
one. A simple linear lift helps here. Write \(f\) for the actual
column of old wall heights, \(C\) for the inverse Gram, and suppose
we already know \(f^\top C f\ge b\). For each available inequality
write \(s_i=a_i^\top f-b_i\ge0\). All the inequalities concern
the same heights. Introduce one symmetric matrix \(Y=ff^\top\)
and use the linear rows
\[
 \langle C,Y\rangle\ge b,\qquad
 a_i^\top Y a_j\ge
 b_i a_j^\top f+b_j a_i^\top f-b_i b_j .
\]
The second is just \(s_i s_j\ge0\). For \(i=j\) it holds for
**every** affine form, regardless of sign. These square inequalities
are also supporting inequalities of \(Y\succeq ff^\top\).

There is no need to keep \(Y\) in the outer LP. Choose arbitrary
nonnegative dyadic multipliers \(w_{ij}\). Then
\[
 \begin{aligned}
 b &\le f^\top C f+\sum w_{ij}s_i s_j\\
   &= f^\top R f+\sum w_{ij}
     (b_i b_j-b_i a_j^\top f-b_j a_i^\top f),\\
 R&=C+\tfrac12\sum w_{ij}(a_i a_j^\top+a_j a_i^\top).
 \end{aligned}
\]
For \(l_i\le f_i\le u_i\) we have
\[
 f_i f_j\le u_i f_j+l_j f_i-u_i l_j,\qquad
 f_i f_j\ge l_i f_j+l_j f_i-l_i l_j.
\]
We may interchange the indices in the upper bound or use both
upper endpoints in the lower bound. Use an upper endpoint of
each coefficient in the quadratic form, since \(f_i f_j\ge0\).
A positive coefficient takes an upper bound and a negative one
takes a lower bound. This gives a linear inequality in the
original heights, even with a nonzero residual \(R\).

The [calculation](products.hpp) looks for weights that make the
residual small. At a trial vector \(f_0\) it proposes a nonnegative
combination of the negative quadratic coefficients of the products
to reproduce \(C\), charging approximately \(s_i(f_0)s_j(f_0)\)
for each product. Products of lower and upper height slacks give
a starting basis. A proposed matrix with a negative quadratic
direction can prompt a new square in that direction. Neither an
optimal basis nor any test of numerical definiteness is required.
The accepted row uses the full residual calculation above.
Work limits can omit rows. They never delete a feasible lift.

The [regression](example.hpp) tests three trial vectors on each
known eight-dimensional lift. It also perturbs the weights and
adds the square of an affine form. A separate contradictory
test uses \(f_i\ge0,\ \sum f_i\le a,\ f^\top C f\ge2D a^2\)
where \(D\ge\max C_{ii}\) and \(a>0\). The products
\(D f_i(a-\sum f_j)\) imply \(2D a^2\le D a\sum f_i\)
since \(C_{ij}\le D\). This contradicts the original simplex
inequality.

## One form of the contact test at every vertex of a face

Work at a vertex \(q\) of a Coxeter face obtained by removing a
\(D_4\), a terminal \(B_j\) or the pair with label seven. Write
\(c_i\) for its incident unit normals and \(M\) for their inverse
Gram. The indices and the inverse are local to \(q\). The value of
\(F\) everywhere still comes from the same original centre.

### A projected opening with a disjoint contact

For a new wall on axis \(i\), let \(\beta\) be its contact
column on the retained normals with a zero at \(i\). Write
\(D=M_{ii}\), \(\rho=(M\beta)_i/D\) and \(K\) for one minus
the retained cost. With reciprocal parameter \(y\) the dropped
contact is \(1/y-\rho\) and the unit time is
\(\sqrt{D-Ky^2}/y\). The new wall has to use the **same**
attachment to the removed diagram in all its products.

For every pair of attachments write the ambient contact as
\(\alpha g-\delta\), where \(g\) is the projected contact.
The [projection formula](#recovering-contacts-with-the-removed-normals)
gives \(0<\alpha\le1\) and \(\delta\ge0\). For a finite cutoff
\(m\), start with the projected values
\[
                 \frac{\cos(\pi/l)+\delta}{\alpha},
                 \qquad 2\le l\le m .
\]
Keep those compatible with the projected spectrum, and include the
whole interval starting at \((\cos(\pi/(m+1))+\delta)/\alpha\)
and continuing to infinity. This last interval contains all
larger finite labels and all disjoint products. Test the retained
contacts first. Use the same attachment of the new wall when
checking its opening and each exterior wall, taking the weakest
bound over the possible attachments of the other wall.

For an exterior wall \(w=(s q-\sum v_j c_j)/z\) the product in
projected coordinates has the form
\[
 g(y)=\frac{s\sqrt{D-Ky^2}-P-Ly}{zy},\qquad
 P=v_i,\qquad L=\beta^\top v-\rho v_i .
\]
Both \(P\) and \(L\) are nonnegative by inverse positivity,
the latter after deleting direction \(i\). On its nonnegative
range \(g\) decreases with \(y\). At an upper endpoint \(u\)
use the least possible contact \(a\) consistent with \(g(u)\)
as a lower bound on \(g(y)\) for \(y\le u\). If \(g(u)<0\),
simply start the search at zero. Set \(B=L+za\). Then
\[
          (Ks^2+B^2)y^2+2PB y\le Ds^2-P^2 .
\]
The positive root tightens \(u\). For the opening use the
same test of allowed contacts and \(y\le1/(\rho+a)\).
Take the largest final upper bound over the new attachments.

For the face cut out by \(I_2(7)\) there is no attachment.
Instead use the third wall of the triangle. With
\(p=\tau q-\sum\lambda_j c_j\) and \(s_0\) as above, take
\(s=s_0\tau,\ P=s_0\lambda_i,\ L=s_0(\beta^\top\lambda-\rho\lambda_i)\)
and \(z=1\). The product is strictly positive since the new wall
is perpendicular to the removed pair and has positive time at
\(p\). It is therefore at least \(1/2\). The
[implementation](second_lift.hpp) checks the inequality at each
update, using a lower bound even if the contact interval reaches
the unbounded tail. A stopped iteration leaves an outer bound.

### Recovering the lengths on the removed axes

Let \(B\) be the inverse Gram of the removed normals.
For a projected wall with attachment \(\gamma_i\) and projected
length \(\sigma_i\), let
\(a_{hi}=(B\gamma_i)_h/\sigma_i\) and write \(a_h\) for the
column indexed by visible walls. The duals in the ambient vertex
are the visible duals divided by \(\sigma_i\) and the restored
duals described in the [displacement calculation](#displacements-in-directions-removed-by-projection).
Their Gram matrix \(P\) has entries
\[
 P_{ij}=\frac{M_{ij}}{\sigma_i\sigma_j},\qquad
 P_{ih}=\frac{(M a_h)_i}{\sigma_i},\qquad
 P_{hl}=B_{hl}+a_h^\top M a_l .
\]
Here \(i,j\) are visible and \(h,l\) restored. An exterior
projected wall with data \(s,v,z\) and lift \(\gamma,\sigma\)
has ambient time \(s\) at scale \(z/\sigma\), and its spatial
coefficients in the original incident normals are
\[
               v_i/\sigma_i,\qquad
               a_h^\top v+z(B\gamma)_h/\sigma .
\]
These formulas follow by taking products with the ambient duals.
An interval hull of all possible attachments contains the true
coefficients even when it treats different occurrences independently.

Apply the [one-axis length calculation](#one-edge-length-at-each-known-vertex)
with this inverse and the ambient dimension. Known exterior walls
are included individually. For other walls keep all spherical
deletion patterns. For a finite opening test the resulting time
and contacts with the known walls. For a disjoint one use the
quadratic comparison just given in the ambient system. At each
surviving finite opening record every other direction the wall
could close. A disjoint opening can close no second direction since
that would retain the disjoint pair. A missing direction therefore
certifies distinct opposites if all known and unknown possibilities
have been tested. Whenever a list or work limit intervenes, retain
the old step estimate and all possibilities of a common wall.

These [comparisons](original_steps.hpp) only impose linear rows
of the [transported form](#the-same-removed-directions-at-another-vertex).
To test them the [regression](example.hpp) reconstructs eight
vertices of the four-dimensional face in the eight-dimensional
chamber. At each it withholds the actual opposite on each of four
removed axes and checks three starting bounds. The time estimate
must retain the actual length and every other edge with that same
opposite. The test includes the full ambient contact column
reconstructed for each visible exterior wall.

## Four directions at a branch

There is a stronger form of the [four-node estimate](#the-branch-with-four-nodes).
At **any** vertex of a compact Coxeter chamber take a trivalent
node and its three neighbours. They induce a \(D_4\). In the span
of their four **full** unit duals there is a feasible displacement
whose squared tangent is at least
\[
                       \frac{2}{1+\sqrt2}.
\]
No component assumption is needed.

In the isolated fork the inverse Gram has diagonal entries
\(4,2,2,2\), centre-to-leaf entries two and leaf-to-leaf
entries one. Consequently each central edge has dual correlation
\(1/\sqrt2\). An attachment can only increase this correlation.
Indeed, to compute it keep just the endpoints of the edge and
eliminate all other nodes. Since a spherical diagram is a forest,
the remaining matrix has off-diagonal \(-1/2\). The two diagonals
can only decrease as further branches are added, by the Schur
complement formula. For diagonals \(d,e\) the correlation of
the inverse is \(1/(2\sqrt{de})\).

If the four opposites are not identical, a central edge has distinct
opposites. Let \(k\) be the least of the three actual correlations.
The two-direction inequality gives squared tangent at least
\(2k/(1+k)\).

For a common opposite \(w\), a minimal empty intersection must
contain \(w\) and all four nodes since deleting any one of them
leaves a vertex. It is Lannér and has at most five nodes. Thus it
is exactly these five. A second attachment to the fork makes a
cycle on fewer than five nodes. At the centre even the smallest
attachment has nonpositive remaining pivot. At a leaf, labels
three and four give positive and zero pivot respectively on the
full diagram, and a label at least six fails on a three-node path.
Only a label five to one leaf remains.

Write \(a=\cos^2(\pi/5)\). The squared time of \(w\) is at
least \(2a-1\) by projection to the four old normals. On
deleting either other leaf the retained cost is at least \(3a/2\)
by projection to the remaining path. Thus the corresponding
squared step is at least
\[
                    \frac{2a-1}{a/2}>\frac{2}{1+\sqrt2}.
\]
In fact a common opposite requires an isolated fork. After either
deletion the other three nodes and \(w\) form an \(H_4\) at the
new vertex. No spherical extension can attach to this component.
For every node of the fork at least one of the deletions retains
it. This rules out every attachment to the original four nodes.
Thus for an extended fork we may always use \(2k/(1+k)\).

### Applying the estimate before restoring the heights

At a vertex of a projected face, include in \(J\) every visible
incident wall which could have an attachment. A visible normal
outside \(J\) equals the ambient unit normal. It is perpendicular
to all four restored dual directions. We may also select some
visible directions, adding their indices to \(J\). Whenever the
selected and restored directions contain a connected tree on
five or more indices, some edge has distinct opposites by the
same Lannér order bound. Use the least correlation on the tree.

Set \(H=F(q)\) and let \(g\) give the heights of visible normals
outside \(J\), with Gram \(G\). If \(t\) is the guaranteed tangent
in the selected directions, then for every \(u^\top G u<1\),
\[
 H\le\sqrt{1-t^2}+t\sqrt{H^2-g^\top G^{-1}g}
   \le\sqrt{1-t^2}+t\frac{H-u^\top g}{\sqrt{1-u^\top G u}}.
\]
This follows by orthogonal projection of the functional at \(q\),
then Cauchy. In the first inequality we discarded its positive
timelike deficit. A deficit known only on the projected chamber
does not enter an ambient comparison. The [check](shift.hpp)
also applies the fork argument inside a Coxeter face, in which
case the bound for that face applies throughout. The
[example](example.hpp) verifies the resulting rows at the known
trivalent vertices and checks the three choices of a shared exit
by direct substitution.

### One finite list for all shared exits at a vertex

Two edges from \(q\) can end on one wall only if that wall
has finite contact with **every** incident normal. Each edge
retains the normal dropped by the other. Consequently one
[opening list](steps.hpp) at the first axis \(i\) covers all
ties with any of the others. The last finite interval still
includes arbitrarily large labels. Add each known exterior wall
separately. For a candidate \(s q-\sum v_j c_j\), retain the set
\[
             T=\{j:v_j>s\sqrt{M_{jj}}\}
\]
and lower bounds on \(s\sqrt{M_{jj}}/v_j\) for \(j\in T\).
This criterion is just intersection before the ideal endpoint on
the ray. Interval comparisons enlarge \(T\) and decrease the
bounds. If the list is incomplete, skip the deduction.

For a pair \(i,j\) and each candidate containing it, let \(a,b\)
be those two lower bounds. Using the weights \(b,a\) on the two
step comparisons gives
\[
 H\le
 \frac{b\sqrt{1-a^2}+a\sqrt{1-b^2}}{a+b}
      +\frac{ab}{a+b}\big(F(U_i)+F(U_j)\big).
\]
Take the largest constant and the largest coefficient over all
these rows and the [different-wall row](#a-stronger-row-when-the-opposites-differ).
The heights are nonnegative. This gives one row regardless of
the unknown equality pattern.

For a connected set of two to four axes use the
[spanning tree comparison](endpoints.md#one-displacement-on-a-whole-component).
Take the minimum of its distinct-wall length and the largest
step bound in the set for each candidate containing the entire
set. These [tests](unions.hpp) use the same list for all pairs
and sets containing the chosen axis. The [control](example.hpp)
withholds a known exterior wall in turn, checks that every
multiple exit it gives is still possible at the actual length,
and tests the resulting rows on the original centre.

## Comparing two Coxeter faces through the same maximum

All the projections here use one vector. For a face through
\(p\), the tangent energy at \(p\) is exactly the squared norm
of its orthogonal projection onto the tangent space of the
face. Indeed \(F(p)=1\) is unchanged by projection. One can
therefore reuse a completed estimate on a second face, even
when the first projection has already removed some directions.

In \(B_9\) or \(B_8+A_1\) remove a terminal \(B_j\) to work
on a face of dimension \(n=9-j\). If one removed a longer
terminal block instead, the resulting face of dimension \(k<n\)
would be contained in the first. Both are Coxeter by the
original removal rule. Its tangent space is obtained inside
the first by setting the last \(n-k\) remaining chain normals
to zero. This follows by restricting the original wall equations.
The factor of rank one, if present, is unchanged.
If the first energy is below \(e\) and the smaller face has
already been proved to cost at least \(b\), the orthogonal
projection onto those \(n-k\) normals costs at most \(e-b\).

In \(E_7+I_2(7)\) write \(d,t,u\) for the squared norms on
the four normals of the fork, the dihedral span and their
orthogonal complement. The spans are mutually perpendicular.
The seven-dimensional energy is \(d+u\). On the other hand the
five-dimensional face obtained by removing the fork has
energy \(t+u\) and type \(B_3+I_2(7)\). The
[seven-dimensional estimate](#using-all-three-corners-of-the-triangle)
gives \(t\le1/5\). Thus a completed lower bound \(t+u\ge b\)
gives both
\[
                   d\le 1-b,\qquad u\ge b-1/5 .
\]
This uses no Coxeter property of the intersection of the two
faces.

For either comparison let \(S\) be the span to be bounded
above, identified by its set of normals in the current vertex.
With incident heights \(f\) and Gram \(G\), its cost is
\(f_S^\top G_{SS}^{-1}f_S\). The [implementation](budgets.hpp)
uses supporting planes for this upper bound. On the complementary
space it uses the projected heights
\(f_i-G_{iS}G_{SS}^{-1}f_S\), which are nonnegative, and the
unchanged duals, so upper bounds on their individual scalar products
give the same linear secant as on the original projected face.
The [audit](../../../scripts/check_compact_energy_scope.py) requires
an earlier unconditional estimate on the specified face of the
same chamber, verifies the projection indices and binds its source.
The [control](example.hpp) exercises both bounds on the actual
eight-dimensional example, with the floors derived from measured
projections in that example.

## Pricing an edge with the height of its ambient wall

Consider a directed edge at any vertex of the projected chamber.
Let \(e\) denote the ambient wall at the far end, \(\sigma\) its
projection length on the face and \(K\) the squared length of
the resulting **unit** projected wall after removing all the
retained incident normals. Thus the projection onto the plane
of this edge has length \(\sigma\sqrt K\). As in the
[endpoint comparison](#a-closing-wall-with-other-contacts), put
\[
 r=\sqrt{1-t^2},\qquad V=(tq-U_i)/r,\qquad e\cdot V=\sigma\sqrt K .
\]
The last identity follows from the two successive orthogonal
projections. Both \(V\) and the original wall belong to the
tangent space at the far end. The norm of the functional on
that space is less than one.

For an upper bound \(h\) on \(F(e)\), take \(c=\sigma\sqrt K\).
If \(c>h\), the upper bound on \(F(V)\) is
\[
                  ch+\sqrt{(1-c^2)(1-h^2)}.
\]
Otherwise one suffices. The same comparison with a subspace
uses the length of the projection of \(V\) on that subspace.
The general ambient wall estimate gives \(h=11/20\).
If the ambient contact \(g\) to another unit wall is a finite
label of at least four, the pair projection gives
\(h\le d\sqrt{1-g^2}\), where \(d^2=1/5\) in dimension nine
and \(d^2=3/20\) in dimension ten. If \(g>1\), the other foot
of the perpendicular gives \(h\le\sqrt{1-1/g^2}\). For a
retained wall with \(0<g<1\), the projection of \(V\) on the
pair has length \(c/\sqrt{1-g^2}\), since \(V\) is orthogonal
to the retained wall. Use the same bound \(d\) on the norm of
the projected functional, or \(\sqrt{49/80}\) for a simple bond.

In this argument \(g\) is always recovered from the projected
product by the [original contact equation](#recovering-contacts-with-the-removed-normals).
All possible attachments of the exit and the other normal are
allowed. The estimate with the least information remains available
on an uncertain contact. For a disjoint projected opening, divide
the closed interval of \(y=1/(\mu+\rho)\) into at most six
closed intervals. Use the upper endpoint in the lower bound for
\(t\), and the **entire** interval in the contact calculation.
Use \(y\mu=1-\rho y\), so the first interval includes unbounded
openings. The [resulting step comparison](#a-price-for-a-perpendicular-closing-wall)
is a linear inequality for each alternative, at a parameter that
can only be shortened. Take the minimum parameter over the
alternatives. Keep the physical length estimate separate.

The [implementation](exit_height.hpp) tests this calculation on
the 392 directed edges in the [one-step control](example.hpp),
using all three interval partitions and the measured wall heights.
On the \(D_4\) face of the same example, the test also recovers
the same upper bound on the tangent at the end of each of the
32 directed edges from the two projections. No wall estimate for
dimension nine is assumed of the eight-dimensional chamber.

## A radius estimate on the exceptional face of type \(D_5\)

Let \(Q\) be the face cut out by a spherical \(D_5\) in a compact
Coxeter chamber. Write \(d=\dim Q\). An angle of \(Q\) need not
be a Coxeter angle. The following lower bounds for every enclosing
ball of \(Q\) suffice:
\[
 \tanh^2 R\ge 309/1000\quad(d=4),\qquad
 \tanh^2 R\ge 3178/10000\quad(d=5).
\]

### The contact gap survives

Use unit normals. Order the five nodes along the stem from the long
end, followed by the two other leaves. Their inverse Gram matrix is
\[
 M=\begin{pmatrix}
 2&2&2&1&1\\
 2&4&4&2&2\\
 2&4&6&3&3\\
 1&2&3&5/2&3/2\\
 1&2&3&3/2&5/2
 \end{pmatrix}.
\]
Each side wall of \(Q\) extends this set spherically. Hence it
is perpendicular to the five or attaches at a single leaf by
a simple bond. The three possible squared projection lengths
are \(1,1/2,3/8\). For two different side walls with ambient
contact \(g\), attachments \(\beta,\gamma\) and projection
lengths \(\sigma,\tau\), their contact in \(Q\) is
\[
                       \frac{g+\beta^\top M\gamma}{\sigma\tau}.
\]
It is zero or at least \(1/2\). Indeed if \(g>0\) this holds
immediately. For two attachments at leaves \(i,j\) use
\(4M_{ij}^2\ge (4-M_{ii})(4-M_{jj})\). In particular \(Q\)
is acute-angled and has the same lower gap on all nonzero
contacts as the original chamber.

### A short component argument using only the gap

Choose a strict centre in \(Q\) and one farthest vertex. Use the
[energy and projection notation](../compact_projection.md#one-point-one-energy-budget).
Let \(e_D\) be the squared norm on a component of the incident
normals. Set
\[
             p_0=2-\sqrt3,\qquad g_0=\sqrt3-\sqrt2 .
\]
The [two-direction argument](../compact_projection.md#releasing-two-directions)
and [pair estimate](../compact_projection.md#inequalities-on-different-components)
use acuteness, the contact gap, compactness and the same centre.
In particular every two components together cost at least \(p_0\).
Within a connected component of rank at least three each edge has
dual correlation at least \(1/\sqrt3\). Indeed, clear a neighbour
of one endpoint other than the other endpoint. This reduces one
diagonal to at most \(3/4\) and cannot decrease the magnitude of
the negative off-diagonal. Further elimination preserves the
inequality. Thus if this component costs less than \(g_0\), every
adjacent pair has the same opposite, so all its axes have one
opposite. The corresponding threshold in rank two is \(p_0\).

Three or more components cost at least \(3p_0/2>g_0\). For exactly
two, suppose their total is below \(g_0\). On a component of rank
at least three the opposite is common. If both have rank two,
one costs less than \(g_0/2<p_0\) and again has a common opposite.
Choose a component \(D\) with such a common wall, of rank at least
two. Choose its axis \(i\) to retain a nonzero contact within \(D\).
This is possible since the wall must contact some node of \(D\).
Thus the cost \(q_i\) on the retained normals is at least \(1/4\).

If this wall also contacts the other component, then \(q_i\ge1/2\)
and the outside cost is at least \(1/4\). If an opposite from the
other component contacts \(D\), the outside cost of this contact
is at least \(1/3\), by clearing one neighbour in \(D\). In either
case the ratio of outside cost to one minus the corresponding
retained cost is at least \(1/2\). By (4) of the
[pair estimate](../compact_projection.md#inequalities-on-different-components)
the sum exceeds \(g_0\).

Otherwise the two chosen opposites, one from each component, have
their spatial parts in perpendicular spaces. Their unit contact
is \(s_i s_j>0\), hence at least \(1/2\). Therefore
\[
 h_i h_j=\frac{s_i^2 s_j^2}{(1-q_i)(1-q_j)}\ge\frac13 .
\]
Equation (5) of the same argument gives at least
\(J(1/\sqrt3)=g_0\), including its alternative when
\(t_i^2+t_j^2>1\). This completes the case of two components.

### A common opposite on all axes

If there is only one component and its cost is below \(g_0\), all
\(d\) axes have the same opposite. Take the **original** walls
of these \(d\) axes, the opposite and the five removed walls.
They contain a minimal nonspherical subdiagram. Each deletion of
one of the \(d+1\) outside walls leaves an actual vertex, so all
\(d+1\) must occur. This is a Lannér diagram in the ambient
Coxeter chamber. Its order is at most five, ruling out \(d=5\).
For \(d=4\) it consists of exactly the five outside walls and is
connected.

Any outside wall \(v\) attached to the removed diagram belongs
to a connected four-node subset of that Lannér diagram. Just grow
a connected set from \(v\) until it has four nodes. Together with
the removed \(D_5\) these nodes form a connected spherical
diagram of rank nine with a branch. It must be \(D_9\).
Consequently \(v\) attaches at the long end of \(D_5\). Two such
attachments have projected contact at least one, impossible
since each pair belongs to a vertex. All projected contacts here
are now ordinary Coxeter cosines. Between perpendicular lifts they
are unchanged, and with the single attachment a finite positive
projected contact can only be \(1/\sqrt2\).

The [four-node common-wall estimate](../compact_projection.md#ranks-three-and-four)
therefore applies and gives \(309/1000\). It needs just the
incident walls and the common opposite. Equivalently these five
walls cut out the whole simplex, since all five vertices are
already present. This proves both bounds. The same argument
without removed normals gives \(309/1000\) for any compact Coxeter
four-chamber. For a compact Coxeter three-chamber the component
pair bound and the three-node common-wall estimate give at least
\(2679/10000\). By continuity these bounds extend to centres on
the boundary, and projection to a convex chamber cannot increase
any distance.

### Linear height bounds on the original projected chamber

Let \(P_J\) have dimension \(k\), energy \(E_J<e\) at the
original maximum and the same functional \(F\) restricted to its
Lorentz span. Let \(L\) be the linear span of the normals cutting out a face of \(P_J\), and let
\(c^2\) be the squared norm of the component of \(F\) on \(L\).
Here \(L\) is a vector space with positive definite metric.
The projection of the centre to \(L^\perp\) has squared timelike
length \(1-E_J+c^2\). Thus if the face has a radius floor \(b\)
for the squared tangent, then
\[
                      1-E_J+c^2\le1-b .
\]
Indeed after normalizing that projection it is a centre for
which every vertex distance has hyperbolic cosine at most
\(1/\sqrt{1-E_J+c^2}\). This reasoning is independent of
whether the original maximum belongs to the smaller face.

For a nontrivially attached wall on a \(D_4\) face use the
\(D_5\) estimate above. For a terminal \(B_j\) removal, the
attached wall extends the removed diagram to \(B_{j+1}\) or
\(F_4\). This gives a Coxeter face of dimension \(k-1\).
A ridge of label at least four in the projected chamber itself
is Coxeter by the same removal theorem. The floors used are as
follows.

| Removed type | \(k\) | Attached facet | Ridge of label at least four |
|---|---:|---:|---:|
| \(D_4\) | 5 | .309 | .2679 |
| \(D_4\) | 6 | .3178 | .309 |
| \(B_2\) | 7 | .715 | .448 |
| \(B_3\) | 6 | .448 | .309 |
| \(B_4\) | 5 | .309 | .2679 |

On a facet this gives \(F(w)\le\sqrt{e-b}\). On a ridge of
contact \(g\) use the projections on its two normals, in
particular \(F(w)+gF(v)\le\sqrt{(1-g^2)(e-b)}\).
For an uncertain attachment retain the weakest applicable bound.
The [checker](../../../scripts/check_compact_energy_scope.py)
checks the inverse and scalar inequalities and binds the
[common-wall calculation](../../../results/compact_common_walls_20261222.json).
The [example control](example.hpp) tests the height rows on all
four projected normals and their six pairs at the maximum of
the known four-dimensional face, using the measured costs there.

## Comparing opposite edges in a right-angled strip

The following observation works in any compact acute-angled
chamber. Consider a polygonal face with a base of length \(L\)
and right angles at its two ends. A unit direction \(-U\)
orthogonal to the base and pointing inwards is parallel along it.
For a base point \(X\) define \(t(X)\) as the greatest \(t\)
such that \(X-tU\) represents a point of the polygon. The
coordinates here are homogeneous. Thus \(t\) is a hyperbolic
tangent.

If different sides close the two perpendiculars at the ends,
then somewhere along the base
\[
                    t(X)^2\ge\frac{1+1/\cosh L}{2}.
\]
To see this, take a point where two distinct closing sides are
active. Such a point exists because \(t\) is the minimum of the
finitely many functions \((-X\cdot e)/(-U\cdot e)\) with
\(-U\cdot e>0\). Compactness ensures that \(t<1\). The side
normals projected into this plane still have nonpositive mutual
products, by the nonnegative inverse of the retained Gram.

At distance \(u\) from the first end write \(Z\) for the unit
tangent along the base and write each projected active normal as
\(sX-AU+BZ\). Then \(A>0,\ s=tA\). The products with the two
end normals give
\[
                -s\tanh u\le B\le s\tanh(L-u).
\]
The product between the two active normals is nonpositive.
Consequently
\[
 1-t^2\le t^2\tanh u\,\tanh(L-u)\le t^2\tanh^2(L/2).
\]
The second inequality follows by writing the product in terms
of \(\cosh L\) and \(\cosh(2u-L)\). This proves the observation.

### The base on the third side of the hidden triangle

Use the [two endpoint frames](#looking-along-the-visible-directions-at-the-other-two-vertices).
Fix \(i\), keep \(T\) and the six other visible walls, and take
the base \(r_0r_1\). Both angles are right because the visible
normals are perpendicular to the hidden triangle. Its length
satisfies \(\cosh L=c/\sqrt{3/4}\), obtained by projecting
\(N_0,N_1\) perpendicular to \(T\). Thus different closing
walls give a tangent greater than \(990/1000\).

For a common closing wall use the greater of its two endpoint
tangents. If this is the original \(W\), both
\(C_hs_W/B_W\) must be less than one. If either is certainly
less than one, no different wall can be common. Otherwise take
the complete list for \(r_0\), now with price cutoff \(991/1000\).
A new common wall has finite contacts \(g,j,d\) on
\(T,N_1,N_0\). Intersect \(d=w_0s_0-V_0g-Z_0j\) with its
finite band and form
\[
 s_1=(j+V_1g+Z_1d)/w_1,\qquad
 K_1=1-(g,d)M_1(g,d)^\top-\beta_{-i}^\top G_{-i}^{-1}\beta_{-i}.
\]
Require \(K_1>0\) and intersect the two intervals for
\(A^2=s_h^2+K_h\). Use a lower bound for
\(\max(s_0,s_1)/A\). Take the minimum over all these possibilities
and the change of closing wall. An incomplete list, or exhaustion
of the work allowance before all smaller alternatives have been
tested, gives no extra inequality.

At any base point \(X\) we have \(F(X)\ge C_0-S_0R\).
Indeed the foot from \(p\) to the base is \(r_0\), and
\(\cosh v-R\sinh v\) increases for
\(v\ge d(p,r_0)\) since \(R\le1/\sqrt5<S_0/C_0\).
If the test finds a uniform tangent \(t\), convexity of the
polygon gives the whole perpendicular segment to that tangent at
some base point. Applying the original maximum inequality there
gives the same two linear tests as at \(r_0\) with this new price.
The [implementation](triangle_ends.hpp) and its
[algebraic controls](example.hpp) check the base length, the
common opening in both frames, and the known-wall price on every
visible axis of the eight-dimensional examples.

## A bound from the opposite sides of an acute polygon

There is also a version of the strip estimate without any right
angle assumption. It uses only two opening walls at the maximum.
It works for projections and uses no discreteness on the polygon.

Release axes \(i,j\) at \(p\). Take the edge in direction
\(-U_j\) as a base of length \(L\), put
\[
 k=U_i\cdot U_j,\quad \delta=\sqrt{1-k^2},\quad
 V=(U_i-k U_j)/\delta,\qquad X(u)=\cosh u\,p-\sinh u\,U_j .
\]
The plane of the polygon has orthonormal frame \(p,U_j,V\)
with \(p\) timelike. The base normal is \(V\). The end side
normals are \(\delta U_j-k V\) and
\(\delta' X'(L)-k' V\) where \(k'\) is the cosine of the
far angle and \(\delta'=\sqrt{1-k'^2}\). Suppose the polygon
has \(m\ge5\) sides.

Write any of the other \(m-3\) projected side normals as
\(s p-B U_j-A V\), using a positive scale. Then \(A>0\)
and
\[
 B\ge k A/\delta,\qquad s\sinh L-B\cosh L\ge k'A/\delta'.
\]
Indeed the weak signs come from acuteness, including products
of disjoint sides. Every point of the polygon has its foot on
the base segment by the end inequalities. Since the side
does not touch that segment, its equation at a point of the
side gives \(A>0\). Thus \(0\le B/s\le\tanh L<1\). Put
\(u_a=\operatorname{arctanh}(B/s)\) for this side and
\(s_*=\sqrt{s^2-B^2}<A\). Then
\[
 \operatorname{arctanh} k\le u_a\le
 L-\operatorname{arctanh} k',\qquad
 t_a(u)=s_*\cosh(u-u_a)/A
\]
where \(t_a(u)\) is the perpendicular tangent at which its
supporting line is met.

At a corner where two of these sides meet, the perpendicular
from \(X(u)\) to the corner has tangent \(t\). Its whole
segment is in the polygon by convexity. In the order from
left to right the first tangent function changes from the
smaller to the larger at \(u\). Their slopes have opposite
signs by the nonpositive product of the two normals and
\(t<1\). Hence \(u_a<u<u_b\) at the change and
\[
  1-t^2\le t^2\tanh(u-u_a)\tanh(u_b-u).
\]
In particular all the \(u_a\) are strictly ordered. If the
first one is \(u_0\), the shortest of the \(m-4\) gaps is at
most \(\Delta/(m-4)\), with
\(\Delta=L-\operatorname{arctanh} k'-u_0\). Some corner
therefore has
\[
 t^2\ge\frac{1+\operatorname{sech}(\Delta/(m-4))}{2}.
\]
We use \(m\ge5\) when the two assigned opening sides have
disjoint projected lines. The [bridge test](polygon.hpp)
can establish \(m\ge6\) by excluding every intermediate side
joining them. Use the weaker bound whenever that test is incomplete.

### Computing the support without hyperbolic functions

Let \(a,b\) be the two openings on axes \(i,j\) with positive
scales as in the [wall representation](wall.hpp). The first
opposite side is \(a\), with
\(c=\tanh u_0=A_{aj}/s_a\). If \(r\) is the squared norm of
the projection of \(b\) to the polygon, then
\[
 e^{-\Delta}=
 \frac{\delta\sqrt r+A_{bi}-k A_{bj}}{\delta(A_{bj}+s_b)}
 \sqrt{\frac{1+c}{1-c}} .
\]
Indeed \(k'\sqrt r=(A_{bi}-k A_{bj})/\delta\) and
\(A_{bj}+s_b=\delta'\sqrt r\,e^L\).
A lower bound on \(y=e^{-\Delta}\) gives a lower bound on
\(q=2y/(1+y^2)=\operatorname{sech}\Delta\). For six or
more sides use \(\sqrt{2q/(1+q)}\).

Write \(X_i=F(U_i)\) and \(X_j=F(U_j)\). For \(u\ge u_0\)
the best lower bound on \(\cosh u-X_j\sinh u\) is
\[
 H(X_j)=
 \begin{cases}
 (1-cX_j)/\sqrt{1-c^2}& X_j\le c,\\
 \sqrt{1-X_j^2}& X_j\ge c.
 \end{cases}
\]
This is a concave function, being an infimum of affine functions.
Replace \(c\) by a lower bound and take a lower chord
\(P-QX_j\) on the allowed range. Its lower endpoint uses
the original edge price. Its upper endpoint is at most
\(s_b/A_{bj}\) since the outward tangent at the far endpoint
is a positive combination of its incident normals. On an
unchanged small component also use the
[component allowance](../compact_small_side.md).
Apply the maximum inequality to the perpendicular segment at
the guaranteed tangent \(t\), shortened as necessary. It gives
the [linear constraint](strip_price.hpp)
\[
 t X_i+(\delta Q-kt)X_j\ge\delta(P-\sqrt{1-t^2}).
\]
For the [algebraic control](example.hpp) take regular right-angled
pentagons and hexagons, with \(\cosh L=(1+\sqrt5)/2\) and
\(2\) respectively. Test the support twice in each case at the
centre \(X_i=X_j=\tanh(L/2)\), including the wider chord
starting at zero.

### The same polygon test at another vertex

Let \(q\) be any certified vertex with both closing walls
known in a pair of directions. Use its own normalized directions
but keep the original functional. Set \(H=F(q)\),
\(X=F(U_j)\). In particular \(0<H\le1\), and the base
minimum is bounded below by
\[
                     H\,G(X/H),
\]
where \(G\) is the function denoted by \(H(\cdot)\) in the
preceding argument. The expression above is concave in \((H,X)\)
since it is the infimum of linear functions. It extends continuously
by zero at the origin within \(0\le X\le H\).

Let \(l,h\) bound the actual base tangent from below and above.
Then \(X\le hH\) by the outward tangent at the far endpoint.
The shorter displacement at tangent \(l\) is feasible, so
\(H-lX\le r=\sqrt{1-l^2}\). The allowed polygon in \((H,X)\)
is contained in the convex hull of
\[
              (0,0),\quad(r,0),\quad(1,J(l)),\quad(1,h).
\]
An affine lower bound at these four points works throughout.
Use the chord \(P-Qx\) of \(G(x)\) on \([0,h]\) first. One
can also take the chord on \([j,h]\) with \(j\le J(l)\)
and use
\[
  (P+D)H-QX-D,\qquad
  D=\frac{r(P-G(0))_+}{1-r}.
\]
Use lower endpoints for the three values of \(G\). The correction
keeps the plane below the graph at \((r,0)\) and at the origin.
The chord on the wider interval needs no correction. This argument
still works if the chosen opening walls have been rescaled.

The [shifted comparison](shift.hpp) uses the two planes from
[the polygon test](strip_price.hpp) only when the projected
openings are certainly disjoint. It drops rows on an undecided
interval. The [control](example.hpp) checks the four corners
for six choices of angle and length interval, with both planes.
It also checks all available comparisons at the vertices
obtained from the actual eight-dimensional lifts.

## Lower bounds on overlapping faces

Consider a second face through \(p\), cut out by the set \(S\)
of incident normals. Its energy is
\[
 u=\xi^\top(C-\widehat C^S)\xi,\qquad
 C^S=(G_{SS})^{-1}.
\]
The hat denotes extension by zeros, and \(C=G^{-1}\).
For a completed comparison on that face we have a lower bound
\(u\ge b\). It concerns the **same** column of original heights
as the other comparisons. Three useful families of linear
inequalities follow.

First, put \(Z_i=F(n_i-\operatorname{proj}_S n_i)\) for \(i\)
outside \(S\). The projected normal is a nonnegative combination
of original normals. Resolving \(x\) in the old dual basis gives
\(u=\sum_{i\notin S}\sqrt{C_{ii}}X_i Z_i\). For intervals
\([a,A]\) on \(X_i\) and \([b_i,B_i]\) on \(Z_i\), either
\[
 A Z_i+b_i X_i-A b_i,\qquad a Z_i+B_i X_i-a B_i
\]
is an upper bound on the product. Substitute one for each term.

Second, remove the indices outside \(S\) one at a time, starting
with the whole set. In a remaining set \(T\) write
\(v=C^T e_i/\sqrt{C^T_{ii}}\), extended by zeros. On deleting
\(i\in T\setminus S\), the squared norm of the projection on the
normals of \(T\) decreases by \(z^2=(v^\top \xi)^2\).
Indeed \(\sum_j v_j n_j\) is the unit direction perpendicular
to the other normals in this span. Hence the sum of these squares
is exactly \(u\) in every deletion order. Bound \(z\) both directly
and by
\[
             z=\sum_j (Gv)_j\sqrt{C_{jj}}X_j .
\]
For \(j\in T\) only \(i\) contributes to this last formula.
Intersect both bounds with \([0,1]\). On the resulting interval
\([l,h]\) replace \(z^2\) by \((l+h)z-lh\). For a trial vector
the best sum of chords can be found by dynamic programming over
subsets, storing the cost and a choice of next index for each
remaining set. Any order yields a valid row. The
[implementation](face_frames.hpp) recomputes all coefficients
from the chosen order with outward rounding. The empty \(S\)
recovers the entire energy.

Finally use the [products of nonnegative linear slacks](products.hpp)
and squares with the matrix \(C-\widehat C^S\) as the starting
quadratic form. The same exact residual check applies term by term.
For all three procedures the [regression](example.hpp) takes the
floor from the measured projection in the known example and checks
the resulting constraints on the actual vector. Each check uses
every removed set of two to four normals for which the measured
remaining squared norm has lower endpoint above \(1/100\).

## Two observations on the same hidden triangle

Keep the [triangle of type \((2,3,7)\)](#a-face-cut-out-by-the-pair-with-label-seven)
and the two hidden unit duals \(U_0,U_1\) at \(p\), indexed here by
the old wall they release. Their inner product is \(c=\cos(\pi/7)\).
Write \(Y_h=F(U_h)\), \(X_i=F(U_i^{\rm vis})\) on a visible axis,
and \(r_h=C_hp-S_hU_h\). Then
\[
 Y_h\ge\frac{S_h}{1+C_h},\qquad
 Y_h\ge\frac{C_h-\sqrt{1-t^2}-t X_i}{S_h}
\]
by testing the endpoints and the visible steps at those endpoints.
Here \(t\) may also be an effective parameter for the linear
inequality, as explained below.

There is a third source of lower bounds. The triangular wall is
\(T=\lambda p-C_0 U_0\) with \(\lambda=S_0\). Write a scaled
visible wall as \(W=s_W p-v_W\), with \(W^2=z^2\). Put
\(g=-W\cdot T=\lambda s_W>0\). We have
\[
 F(W)+g(\lambda-C_0Y_0) \le
 \begin{cases}
 \sqrt{z^2-g^2}\,d & g<z,\\
 \sqrt{g^2-z^2} &g>z.
 \end{cases}
\]
Indeed \(W+gT\) is perpendicular to \(T\). In the first case it
lies in the span of two meeting normals, where \(d^2=49/80\)
suffices for a simple contact and \(d^2=1/5\) for a multiple one.
In the second case its normalization is the foot on \(T\) of
the common perpendicular. This foot belongs to the original chamber
since both coefficients are positive and every other wall has
nonpositive product with each of them. Skip the comparison if
the interval cannot decide between these cases.

Choose any one affine lower estimate \(L_h\) on each \(Y_h\).
If \(R\) denotes the norm of the hidden component of the
functional, Cauchy gives the single comparison
\[
 aL_0+bL_1\le \sqrt{a^2+b^2+2cab}\,R\qquad(a,b\ge0).
\]
Use both \(R\le\sqrt{1/5}\) and
\(R\le(1-\langle X_*,X\rangle)/\sqrt{1-|X_*|^2}\) for any
visible trial vector of norm less than one. The second follows
by applying Cauchy to the two vectors
\((X_*,\sqrt{1-|X_*|^2})\) and \((X,R)\).
The choice of estimates and multipliers at a trial point affects
only which valid rows enter the LP.

At \(r_h\) the [ambient wall comparison](#pricing-an-edge-with-the-height-of-its-ambient-wall)
applies directly to each alternative for the closing wall \(e\).
For scaled time \(s\), axial coefficient \(A\) and scale \(z_e\)
the squared projection of the reverse tangent onto \(e\) is
\((A^2-s^2)/z_e^2\). On a retained pair with contact \(u\) divide
this quantity by \(1-u^2\). The two discarded walls can give
individual height bounds on \(e\), though a projection formula
for a retained pair need not apply to them.

To see exactly what is used, let \(H=F(r_h)\le1\) and let
\(t\) bound the actual hyperbolic tangent from below. With
\(F(V)\le h\) on the reverse unit tangent at the far end, we get
\(X_i\ge tH-\sqrt{1-t^2}\,h\). Set
\(a=(t-\sqrt{1-t^2}\,h)_+\) and \(t'=2a/(1+a^2)\).
When \(t'>t\), multiplying the last estimate by \(t'\) gives
\[
 H-t'X_i\le 1-t'a=\sqrt{1-(t')^2}.
\]
This replacement is only used to price the step. The
[endpoint code](triangle_ends.hpp) keeps the original metric
parameters for contact and continuation tests. The
[control](example.hpp) evaluates the simultaneous comparison
on equal projections on the two old duals and checks two
reverse-tangent estimates.

### The other two bases

Fix a visible direction \(i\). On the segment from \(p\) to
\(r_h=C_h p-S_h U_h\) consider again the inward perpendicular
\(-U_i^{\rm vis}\). Write \(a=s_W/A_{Wi}\), \(b=S_h/C_h\).
If the old wall \(W\) closes both ends, the far tangent is \(C_h a\).
Otherwise use the [change of closing wall](#comparing-opposite-edges-in-a-right-angled-strip).
Thus at some point of this base a tangent of at least
\[
             t=\min\{C_ha,\sqrt{(1+1/C_h)/2}\}
\]
is feasible. This argument uses only the two right angles.

Every point on any of the three bases has height at least
\(\sqrt{1-R^2}\). Indeed minimizing \(\cosh v-R\sinh v\)
over all \(v\ge0\) gives this lower bound. Hence for a tangent
guaranteed somewhere on a base we may impose
\[
     t X_i+\sqrt{1-t^2}\ge |X|\ge\sqrt B,\qquad
     t X_i+\sqrt{1-t^2}\ge \langle w,X\rangle\quad (|w|\le1),
\]
where \(B\) is the verified floor for the visible energy.
Use the same floor to bound \(R\le\sqrt{1-B}\).

Two explicit points also give affine lower estimates on \(Y_h\).
Suppress the superscript on \(U_i^{\rm vis}\). Write
\(P=p-lU_i-mU_h\), with either
\[
 (l,m)=(a,\min\{b,(1-a^2)/b\})
 \quad\text{or}\quad
 (l,m)=(\min\{a,(1-b^2)/a\},b).
\]
The projected normals of the openings are proportional to
\(a p-U_i\) and \(b p-U_h\) because their two spatial parts are
in different components. Both inequalities hold at \(P\), and
the released old normals have nonpositive product with \(P\).
For all remaining walls use
\[
 P=(1-la-mb)p+l(a p-U_i)+m(b p-U_h).
\]
The coefficients are nonnegative. The two projected normals
are positive multiples of original walls plus nonnegative
combinations of retained walls, and the retained products with
\(P\) are zero. In either formula \(l^2+m^2\le1\), with a null
point precluded by compactness. Normalize and impose
\[
                l X_i+mY_h\ge1-\sqrt{1-l^2-m^2}.
\]
These are a single corner when the openings meet and the two
feet otherwise. The regression checks both choices on both
bases for one meeting and one disjoint pair.

## Moving in several directions with some walls still unknown

At a vertex \(q\) let \(U_i\) be unit duals and \(t_i\) the edge
tangents. Write an exterior wall as \(w=sq-v\), \(s>0\). The ratio
\[
                       a_{wi}=\langle v,U_i\rangle/s
\]
is \(1/t_i\) when \(w\) closes the edge \(i\). It is at most
\(t_i\) otherwise. Indeed the actual closing wall, projected off
the retained normals, is a positive multiple of \(t_iq-U_i\).
It differs from a positive multiple of that wall by a nonnegative
combination of retained normals. Its product with \(w\) is
nonpositive by acuteness, giving the claimed inequality.

Choose any set \(J\) of directions with bounds \(t_i\le b_i\).
For each \(i\in J\), keep one row \(B_i\) of coordinatewise
upper bounds on \(a_{wj}\) for walls that can close \(i\). Take
the maximum over the whole remaining list of possible choices,
using \(b_j\) for a choice that does not close \(j\) whenever
this improves the estimate. At the original maximum \(p\) one
also has \(t_i\le 2X_i/(1+X_i^2)\), increasing for
\(0\le X_i\le1\). At another vertex
there is a useful variant for an axis with no fixed opposite.
Each known ratio \(a>0\) gives the lower bound
\(\min(a,1/a)\le t_i\). If \(l_i>0\) is a proved lower bound
obtained this way, use \(1/l_i\) in the column of the first
row. It covers all ratios in that column, including the one
at a still unknown closing wall. A known closing wall of another
axis can use its actual ratio in this column, bounded also by
\(1/l_i\). No extra row for this missing opposite is needed.

For any nonnegative \(\alpha\) supported on \(J\), put
\[
 u=\sum_i\alpha_i U_i,\qquad
 L=\max\{b\cdot\alpha,\ \max_{i\in J}B_i\cdot\alpha\}.
\]
The first row handles every wall closing none of the selected
edges. Thus every exterior wall has nonpositive product with
\(Lq-u\). The incident walls do too, by duality. If
\(0<L\le|u|\), shortening the displacement to \(q-u/|u|\)
gives a feasible future null vector, contrary to compactness.
For \(L>|u|\), normalize the point and obtain
\[
                 L F(q)-F(u)\le\sqrt{L^2-|u|^2}.
\]
Every bound uses the original functional. In particular a new
vertex is never declared to be another maximum.

The [ray test](ray_price.hpp) chooses proportions in groups of
two, three or four directions. For a proposal one can look at
vertices of the small polytope where the maximum defining \(L\)
is at most one. In its positive orthant a vertex has as many
independent tight rows as coordinates. Their differences give
proportions. The calculation does not require any of the proposed
equalities to hold. The checker takes nonnegative dyadic weights,
recomputes the maximum and norm with outward rounding and
uses only the resulting verified inequality. Increasing \(L\)
is safe since the displacement is then shorter. The
[positive checks](example.hpp) place the actual walls on both
sides of every prefix of their list, then use known axes at
the other certified vertices in the examples.

### Interval and scope checks

A pair of interval updates can leave a proposed lower endpoint
above the proposed upper endpoint before the next intersection.
The [intersection test](exterior.hpp) compares the maximum of
both lower bounds with the minimum of both upper bounds, including
when one proposed interval already has reversed endpoints. It
keeps equality. A [second price](tilted.hpp) on the same coordinate
starts at the updated bound. The regression checks both orders
of the crossed pair from the interrupted run `cw190` and a
one-point intersection. That interrupted computation contributes
no covering region.

The [scope checker](../../../scripts/check_compact_energy_scope.py)
validates each face allowance announcement with its own dimension
before passing the case text to the older wall parser. It verifies
the exact declared allowance. The first audit of `cw189` failed
at this interface. The corrected replay reads the original log.

## Transferring a split between two faces

Suppose a Coxeter face is obtained by clearing an incident
set \(S\) at the maximum. The surviving unit duals \(U_j\)
do not change. They were already perpendicular to \(S\) and to
every other surviving normal. Projecting and then normalizing
those normals preserves these perpendicularities and the positive
sign. Thus the energy on a span of surviving unit duals is the
same in both comparisons. An energy split on the first \(l\)
directions transfers if their set is the original first \(l\)
after renumbering. Equality of their spans suffices.

For a split on the opening wall of a surviving axis \(i\)
it is enough that the old normal \(n_i\) and its closing
wall \(w_i\) are both perpendicular to \(S\). The first
test is immediate from the incident Gram matrix \(G\). For
the second put \(J=\{1,\dots,n\}\setminus\{i\}\).
The replacement at the edge endpoint is spherical. Thus
\[
       \beta^\top(G_{JJ})^{-1}\beta < 1,\qquad
       \beta_j=-w_i\cdot n_j\quad(j\in J).
\]
If \(((G_{JJ})^{-1})_{jj}\ge4\) for every \(j\in S\), a
nonzero contact on \(S\) is impossible. This uses the gap
at \(1/2\) and inverse positivity. In particular the opposite
wall retains its unit scale. For \(D_{10}\) with the fork
removed, deleting either of the first two axes leaves a
component of type \(D_9\) or \(D_8\) containing the fork.
Its two short leaves have inverse diagonal \(9/2\) or \(4\),
and the other two nodes have larger diagonal. Both axes pass.

The label of the opening, whether its contact is disjoint,
and the vanishing of all transverse contacts are therefore
unchanged. Each surviving transverse contact only receives
a positive scale factor. On a disjoint opening, \(y\) is
also unchanged because \(A_{wi}=\sqrt{C_{ii}}/y\) on the
unit wall. Both the axial coefficient and the length of
the unnormalized dual stay fixed. Indeed neither \(w_i\)
nor \(n_i\) has changed. On the singleton the already
proved pure opening gives the same conclusion directly.

The [scope checker](../../../scripts/check_compact_energy_scope.py)
uses the original numbering to compare events. In particular
the three surviving axes at the \(D_4\) face in \(E_7\)
are numbered \(6,2,1\) in that order. It computes each needed
inverse diagonal by rational elimination before transporting
a wall split. For a Gram matrix with diagonal other than one
the unit inverse diagonal is the old diagonal divided by the
last pivot. The orthogonal pair of label seven instead uses
\(1/\sin^2(\pi/7)>4\) directly. A conditional estimate on
one face can be used on a second face only if its original
event contains the entire event being tested.

## Reading the same face bound at several vertices

Write \(P\) for the chamber in the current comparison. It may
itself be a Coxeter face. We continue to normalize the restricted
functional \(F\) by \(F(p)=1\). At another vertex \(q\) put
\(H=F(q)\), let \(m_i\) be its incident unit normals and write
\(B\) for their Gram matrix, \(C=B^{-1}\),
\(f_j=F(m_j)\). Write \(X_j=F(U_j)\) for the evaluation on the
unit dual at \(q\). Then \(X_j=(Cf)_j/\sqrt{C_{jj}}\). Put
\(T=-p\cdot q\). Acuteness gives
\[
     1/T \le H\le 1,\qquad
     H^2 - f^\top C f=1-E .
\]
Indeed \(p=Tq-\sum_i a_i m_i\), where \(a_i\ge0\) by inverse
positivity. The second identity is invariance of the Lorentz norm.

Let \(S\) be a proper subset of incident indices. Suppose that
\[
          1-E+f_S^\top B_{SS}^{-1} f_S \le \delta <1.
\]
The left hand side is the timelike square after projecting off
the span of the chosen normals. One can take \(\delta=1-b\)
when the cleared energy at \(p\) is at least \(b\) for the same
face. **Any subset** of the defining normals still incident at
\(q\) works. Replacing the whole span by a smaller span can only
decrease the squared length of the spatial projection. A
comparison on the entire chamber corresponds to the empty set.

For \(j\notin S\) write
\(Z_j=f_j-B_{jS}B_{SS}^{-1} f_S\ge0\). Eliminating the \(S\)
coordinates in \(B(Cf)=f\) gives
\[
 H^2-\delta
 \le f^\top C f-f_S^\top B_{SS}^{-1} f_S
 =\sum_{j\notin S}\sqrt{C_{jj}} X_j Z_j .
\]
Every known exterior wall gives \(X_j\le H\bar t_j\) with
\(\bar t_j\) the upper bound on the edge tangent used in
[the full chamber comparison](#a-lower-bound-for-the-energy-at-another-vertex).
Use one when there is no better upper bound. These inequalities
use the fixed centre on the inner side of the known wall.

Set \(c\) equal to the lesser of certified upper bounds on
\(T\) and \(1/\sqrt\delta\), both at least one. The resulting
linear inequality is
\[
 (1+\delta c) H
 \le \delta(1+c)+\sum_{j\notin S}\sqrt{C_{jj}}\bar t_j Z_j .
\]
If \(H\ge 1/c\), divide by \(H\) and use
\[
 H-\delta/H - (1+\delta c)H +\delta(1+c)
       =\delta(1-H)(c-1/H)\ge0 .
\]
Otherwise \(c\ge1/\sqrt\delta\), and already
\((1+\delta c) H\le\delta(1+c)\).
This gives the same row in both ranges without splitting on \(H\).

Two other sources of \(\delta\) are useful at different vertices.
A connected set of two to four nodes with a multiple bond or the
four-node branch gives a Coxeter face by the removal theorem.
The squared-tangent floors in dimensions three through eight are
\( .2679,.309,.448,.715,.80,.85\), respectively, as in
[the face comparisons](#linear-height-bounds-on-the-original-projected-chamber)
and the radius checks there and above. Project the centre onto the
span of the face to get \(\delta=1-b\) as before. Alternatively
a lower bound \(a\) for \(E\) and an upper bound \(u\) for the
squared projection onto a span give \(\delta=1-a+u\).
For unchanged ambient unit normals we use \((11/20)^2\) for a
single normal, \(49/80\) for the simple bond, and \(1/5\) for a
multiple bond. The latter is valid also in dimension ten.

The [calculation](moving_faces.hpp) solves
\(B_{SS}Y_S=-B_{S,S^c}Y_{S^c}\) by interval bordering, with
\(Y_j=\sqrt{C_{jj}}\bar t_j\) for \(j\notin S\). This makes
the sum \(Y^\top f\). Undecided pivots, infrequent proposals and
slack at a trial point may omit rows. Acceptance always uses
the original linear inequality after substituting \(H,f\).
The [geometric check](example.hpp) measures the projected
energies directly for sets of one to three old walls, rounds
the lower bounds down and transports those bounds to the
other vertices. It checks every resulting row and also checks
the universal face bounds and the invariance of \(1-E\).

When intervals for the known heights are available one can
sharpen two coefficients without another geometric argument.
Suppose \(0<h\le H\le d\le1\). Include \(1/h\) in the minimum
defining \(c\) and use
\[
        (1+\delta c/d)H-\delta(c+1/d)
\]
on the left. This is the chord between \(1/c\) and \(d\).
On \(1/c\le H\le d\) its error below \(H-\delta/H\) is
\(\delta(d-H)(c-1/H)/d\). Below \(1/c\) we must have
\(1/c\le\sqrt\delta\) and the line is nonpositive there.

For the second improvement write a known exterior wall at
scale \(z\) as \(s q-\sum v_i m_i\) and put
\(A=v_j/\sqrt{C_{jj}}>0\). Then
\[
 A X_j=sH-z F(w)-\sum_{k\ne j}
              (v_k-v_j C_{kj}/C_{jj}) f_k
\]
where \(w\) is the unit normal. The coefficients in parentheses
are nonnegative by the inverse on deleting \(j\). With \(l\)
a lower bound on the two subtracted terms together, we may
use \((s-l/d)/A\) as an upper bound on \(X_j/H\) in that
row. This last bound need only hold for the ratio of heights.
The true edge tangent may be larger.

## Keeping the known heights in a return step

For a fixed alternative, let \(\mathcal A\) be a unit spatial
vector with \(\mathcal A\cdot x\ge h>0\) from a positive
combination of the current linear inequalities. Put
\(g=\sqrt{e-h^2}\) for a current energy ceiling \(e\).
For each known unit wall \(w=s p-v\), set
\(t=v\cdot\mathcal A\). Then
\[
 F(w)\in s-t[h,1]+[-r,r],\qquad
 r=g\sqrt{1+s^2-t^2}.
\]
This is Cauchy on the orthogonal complement of \(\mathcal A\).
One can intersect this interval with direct substitution in
either the old heights or the unit dual evaluations. Also
\(0\le F(w)\le1\) by resolving the functional at a vertex on
that wall. The [calculation](shift.hpp) keeps one such interval
per wall in the original coordinates.

### Bounding an unknown height

At a known vertex \(q\) consider the full list of possible
closing walls on a released axis \(i\). The comparison for
a *new* wall \(w\) may use every known distinct wall \(d\).
Write \(\gamma=-w\cdot d\) for the ambient unit contact.
If \(F(d)\ge l\ge0\), both of the following inequalities hold
for a positive finite contact,
\[
 F(w)\le R\sqrt{1-\gamma^2}-\gamma l,\qquad
 F(w)\le(R\sqrt{1-\gamma^2}-l)/\gamma.
\]
They follow by taking the two unit directions perpendicular
to one of the normals in their span. Use \(R^2=49/80\) for
a simple bond, or \(1/5\) in nine dimensions and \(3/20\) in
ten for a multiple bond. The two bounds are decreasing, so
use the smallest possible contact and the larger applicable
\(R\). For a disjoint contact use exactly the same two formulas
with \(R=1\) and \(\gamma\) replaced by \(1/\gamma\).
These follow by evaluating \(F\) on the two feet of the common
perpendicular. Take the larger allowable height if the type is
uncertain, and the original allowance if orthogonality is possible.

For a projected normal \(d'\) the ambient unit normal has
the form \(d=\sigma d'-u\), with \(u\) in the removed span,
\(|u|^2=1-\sigma^2\). Thus a lower bound \(l'\) on \(F(d')\)
gives
\[
 F(d)\ge \sigma l'-\sqrt{(1-\sigma^2)(1-b)}
\]
for a current visible energy floor \(b\). This uses the
orthogonal splitting of the original vector with squared norm
less than one. The same formula bounds the projected height
from above when an ambient upper bound is known. The contact
test keeps every possible pair of attachments before taking
the weakest resulting inequality. On the seven-dimensional
face perpendicular to the pair of label seven, include the
known triangular wall, using its lower height
[computed in the original normalization](#unit-walls-on-the-face-perpendicular-to-the-pair-of-label-seven).

### From the closing normal to the reverse tangent

Let \(m_j\) be the unit normals at \(q\), \(B\) their Gram,
\(C=B^{-1}\), and \(J\) the indices other than \(i\).
Write \(w'\) for the possible closing normal in this chamber
and \(\beta_j=-w'\cdot m_j\) for \(j\in J\).
Set \(a=B_{JJ}^{-1}\beta\),
\(k=1-\beta^\top a>0\). Then the unit reverse normal is
\[
             V=(w'+\textstyle\sum_{j\in J}a_j m_j)/\sqrt k .
\]
All the coefficients are nonnegative. Thus upper bounds on the
individual heights give an upper bound on \(F(V)\). Equivalently
\(a_j=(C\beta)_j-C_{ij}(C\beta)_i/C_{ii}\) after inserting
zero at \(i\). Also \(V\) is entirely in the span of the
connected component of \(w'\) in the spherical replacement.
If this component of rank \(r\) has a multiple bond, or a
branch and \(r\ne5\), it is neither type \(A\) nor \(D_5\).
The face is Coxeter. With a radius floor \(b_0\) in dimension
\(n-r\) we obtain \(F(V)^2\le e-b_0\) by projection.
Here \(n\) denotes the current chamber dimension, so in the
face calculation no radius bound is transferred from a higher
dimension. Uncertain connections may omit this comparison.

For tangent \(t\) the identity
\[
        F(V)=(tF(q)-F(U_i))/\sqrt{1-t^2}
\]
now gives the [return price](#pricing-an-edge-with-the-height-of-its-ambient-wall).
For a disjoint opening the [implementation](exit_height.hpp)
uses intervals in its reciprocal coordinate \(y\). The scaled
time is \(\sqrt{C_{ii}-k y^2}\), the scaled contact on the
released axis is \(1-y(C\beta)_i/C_{ii}\), and the other
contacts are \(y\beta_j\). These same intervals are used on
all known walls. The interval containing zero retains
unbounded distances and can omit this refinement. The
[example control](example.hpp) uses the measured heights of the closing
walls in dimension eight. It checks the disjoint contacts and the projection formula
with the actual old heights. The finite-contact estimates for
ambient dimensions nine and ten are disabled on this example.

## A strip across the common perpendicular

In the polygon obtained by releasing two directions at \(p\)
let \(A,B\) be the outward unit normals of the two projected
opening sides. Suppose they are disjoint with
\(g=-A\cdot B=\cosh D>1\). The two feet of their common
perpendicular belong to the polygon by acuteness. Every point
on it has the form
\[
 X(u)=\frac{\cosh(D-u) A+\cosh u\,B}{\sinh D},
       \qquad 0\le u\le D.
\]
Let \(R\) be the unit normal to this segment pointing away
from \(p\). To compute it, project \(p\) orthogonally off
the span of \(A,B\), negate and normalize. In particular
\(p\cdot R<0\). The old two sides cannot cut off the
perpendicular rays \(X(u)+tR\), since \(R\) is a positive
combination of \(A,B\) and \(-p\).

First suppose that no one side joins \(A\) to \(B\) on the
side away from \(p\). In this case no further wall passes
through either foot. A wall through one foot would be
perpendicular to both openings, and contain the other foot.
Cut along the common perpendicular. The new base has two
right angles and different closing sides at its ends.
The [right-angle comparison](#comparing-opposite-edges-in-a-right-angled-strip)
provides a feasible segment at some base point to tangent
\[
                  t_*=\sqrt{(1+1/g)/2}.
\]

If a side joins the openings, the [bridge calculation](polygon.hpp)
bounds the two endpoint tangents for this possibility. Take the
larger of the two lower bounds. We need a segment somewhere
on the base and either end suffices. Minimize over every
remaining bridge possibility and \(t_*\), with zero allowed.
An incomplete list contributes no extra constraint. In
particular a bridge with two long steps still counts as a
bridge in this test. No assumption that all projected
angles are Coxeter angles enters the comparison.

Write \(a=F(A)\) and \(b=F(B)\), both nonnegative by projection.
For the resulting tangent \(t\) a simple linear inequality is
\[
                (a+b)/\sinh D+t F(R)\le \sqrt{1-t^2}.
\]
A stronger coefficient is possible because the true minimum
of \(F(X(u))\) is
\[
 \frac{\sqrt{a^2+2gab+b^2}}{\sinh D}
  =\frac{a+b}{\sinh D}
     \sqrt{1+2(g-1)\theta(1-\theta)},\qquad
 \theta=\frac a{a+b}.
\]
Indeed \(\tanh u=a\sinh D/(ga+b)\) at the minimum.
If \(a+b=0\) both minimum terms vanish. Otherwise enclose
\(\theta\) using the original height bounds, replace \(g\) in
the square root by a lower bound at least one, and take a
lower chord of the concave factor. Multiplying through by
\(a+b\) keeps the comparison linear. A singleton interval
uses the limiting slope. The secant, extended to zero
and one, has values at least one by concavity on the full
interval. The weaker coefficients therefore remain available.
No sign assumption on \(F(R)\) is needed.

The [control](example.hpp) uses a regular right-angled hexagon,
where \(g=3\). At its centre with \(F(p)=1\) both \(a,b\) are
\(1/\sqrt3\) and \(F(R)=0\). The stronger inequality is an
equality. The test also checks the chord on 165 choices of
interval and argument and applies the polygon construction
at the known eight-dimensional vertices.

## Going past the feet of a common perpendicular

The [two feet](README.md#the-polygon-beyond-the-perpendicular-feet)
are often more useful when measured from the preceding vertex of the
polygon. Let \(U=U_i\), \(k=U_i\cdot U_j\),
\(\sigma=\sqrt{1-k^2}\), \(V=(U_j-kU)/\sigma\).
Then \(F(V)\ge0\), since deleting \(i\) leaves a nonnegative
inverse Gram. After clearing all the other incident normals, write
the next two sides of the polygon as
\[
 A'=\alpha(ap-U)-uV,\qquad B'=s_Bp-B_iU-vV.
\]
Here \(\alpha=A_i\), \(u=(A_j-kA_i)/\sigma\), and
\(v=(B_j-kB_i)/\sigma\) are nonnegative. Assume these projected
sides are disjoint. At the first endpoint put
\[
 \rho=\sqrt{1-a^2},\quad Q=(p-aU)/\rho,\quad
 Y=(ap-U)/\rho,\quad z^2=\alpha^2\rho^2+u^2 .
\]
Along \(A'\) the forward unit tangent is
\(T=(-uY-\alpha\rho V)/z\). The foot on this side has tangent
\[
 f=\frac{B'\cdot T}{-B'\cdot Q}
   =\frac{\rho^2\alpha v+u(as_B-B_i)}{z(s_B-aB_i)} .
\]
Indeed the tangent there is perpendicular to \(B'\).
The signs follow from \(A'\cdot B'<0\) and \(Q\) being on
the interior side of \(B'\). The foot belongs to the polygon.
If the step beyond the foot has tangent at least \(l\), the point
at tangent \(t=(f+l)/(1+fl)\) from \(Q\) is feasible. The
[polygon calculation](polygon.hpp) supplies such a lower bound
using every possible next side. Exchanging the axes supplies the
other comparison.

Put \(X=F(U)\). We have \(J(a)\le X\le a\) by the endpoint
comparison and the nonnegative height of \(A'\). Thus \(F(Y)\ge0\).
Take upper bounds \(m,b\le1\) for \(tu/z,t\alpha\rho/z\).
The single new inequality is
\[
 \frac{1+mX-a(m+X)}{\sqrt{1-a^2}}-bF(V)
       \ \le\ \sqrt{1-t^2}.
\]
One may use any fixed smaller \(t\ge0\) in all its terms. On an
interval of \(a\), minimize the fraction first. Its minimum occurs
at \((m+X)/(1+mX)\) clipped to that interval, with interior value
\(\sqrt{(1-m^2)(1-X^2)}\). The minimum is concave in \(X\), being
the infimum of affine functions. The chord on the current interval
of \(X\) gives a linear necessary condition. The calculation uses
a lower endpoint value at either end of this chord.

### One direction in the triangle of label seven

In the [marked triangle](triangle_ends.hpp) the two directions
are orthogonal. Denote the second unit dual by \(V\), and the
retained normal in the dihedral pair by \(H\). The two projected
sides are
\[
 A'=\alpha(ap-U),\qquad B'=\gamma(bp-V).
\]
We use this comparison for \(\Delta=a^2+b^2-1>0\). At \(Q\)
the other side projects to time \(b\gamma/\rho\) and axial
coefficient \(\gamma\). Thus the tangent to the foot is
\(r=\rho/b\).

Let \(e\) be the actual next wall after \(A\). Project it off
the same retained set \(S\), writing
\[
 e'=s p-d U-D V,\quad K=(e')^2,\qquad
 u=-e'\cdot A'/\alpha,\quad w=-e'\cdot B'/\gamma.
\]
All projected contacts are nonnegative, \(K>0\), \(D>0\),
\(d=as-u,\ D=bs-w\). The step from \(Q\) has tangent \(Z\)
satisfying
\[
 Z=\frac{s-ad}{\rho D}=r+\frac{rw+au/\rho}{D},
 \qquad D^2(1-Z^2)=K-u^2/\rho^2 .
\]
For any lower bound \(L\ge0\) on
\((rw+au/\rho)/\sqrt{K-u^2/\rho^2}\) this gives
\[
 Z\ge\frac{r+L\sqrt{1+L^2-r^2}}{1+L^2}.
\]
The right side increases in both arguments, by the equivalent
inequality \(Z\ge r+L\sqrt{1-Z^2}\). We use the reversed formula
at the other end.

If the next sides differ, the projected side of \(e\) misses
\(B'\). Otherwise the two lines meet in the polygon by acuteness
and the side joins both. Parallel lines would give an ideal point.
Hence \(w\ge\sqrt{1-b^2}\sqrt K\), and we can take
\(L=r\sqrt{1-b^2}\). If there is a common next side, all its contacts
with \(S,A,B\) are finite Coxeter contacts. There is at most one
nonzero contact on each component of \(S\). The [check](hidden_gap.hpp)
uses every such choice with the whole high-label interval. It
computes \(K,u,w\) by orthogonal projection. Sphericity at the two
new vertices requires \(u^2<\rho^2 K,\ w^2<(1-b^2)K\), so
\(K-u^2-w^2>0\). The norm equation has the unique positive solution
\[
 s=\frac{au+bw+\sqrt{(au+bw)^2+\Delta(K-u^2-w^2)}}{\Delta}.
\]
Recover the original wall by subtracting the clearing coefficients
on \(S\). Its contacts with the two omitted normals and all other
known visible walls belong to the full Coxeter spectrum. Those
visible walls have zero \(V\)-coefficient, so none equals \(e\).
The minimum over the surviving choices and the separate-side price
gives two lower bounds. A limit on this check discards the entire
extra comparison.

At \(Q\) apply the chord above with \(m=0\). At the other vertex
\(b\) is fixed. These two calculations give affine lower bounds for
the same \(F(V)\). Insert them in the
[joint triangle comparison](triangle_ends.hpp), preserving the same
two hidden heights across the visible walls.

## A linear comparison at a vertex away from the maximum

Let \(q\) be a known vertex, \(U\) an incident unit dual,
\(H=F(q)\), and \(Y=F(U)\). Both are nonnegative and \(H\le1\).
If the edge has tangent \(T\), the outward unit tangent at its other
end, pointing in the direction of travel, is
\[
             V=\frac{Tq-U}{\sqrt{1-T^2}} .
\]
The [return estimates](exit_height.hpp) bound \(F(V)\) by
\(c\ge0\), using the ambient unit closing wall and the spherical
contacts at the far endpoint. This is where a projected edge can
still use a contact in the original chamber. In particular, when
the two original walls have cosine \(\gamma\ge1/\sqrt2\), the
height bound on the closing wall uses the factor
\(\sqrt{1-\gamma^2}\) times the radius bound on this pair.
The clearing coefficients and the length of the projection of
the original unit wall must be retained.

Take any proved lower bound \(t\le T\), put \(r=\sqrt{1-t^2}\),
and fix enclosures \(H\le h,\ l\le Y\le u\). The segment and the
return comparison give, respectively,
\[
                   H-tY\le r,\qquad tH-Y\le cr.
\]
The latter follows by decreasing the true tangent on the left
and increasing the square root on the right. For \(t>0\), subtract
\(Y\) from the first height estimate and use each of the two upper
bounds in the second. This gives the single row
\[
 H-Y\ \le\
 \min\big\{r-(1-t)l,\ (1-t)h+cr,\ ((1-t)u+cr)/t\big\}.
\]
It is important that \(h\) can be appreciably smaller than one.
Take the largest right side over the possible exits. The stored
number \(\sqrt{1-B^2}\) for a right side \(0\le B\le1\) is an
ordering key for this calculation. Since \(B\le r\), alternatives
with lower tangent at least that key cannot increase \(B\).
The key is used only to add \(H-Y\le B\). It supplies no geometric
step or incidence. A negative right side can be weakened to zero.

When two directions could have the same closing wall, use both
comparisons on that wall before maximizing over possible walls.
Write \(k=U_i\cdot U_j\ge0\). Inverse positivity after deleting a
direction gives \(Y_j\ge kY_i\) and \(Y_i\ge kY_j\). If the two
return bounds give \(B_i,B_j\), then
\[
 H-\tfrac12(Y_i+Y_j)
 \le\min\{\tfrac12(B_i+B_j), B_i+\tfrac12(1-k),
                          B_j+\tfrac12(1-k)\}.
\]
For different walls the two-direction comparison has coefficient
\(\sqrt{k}/(1+k)\le1/2\) on their sum. For a common wall the
weighted combination of the two segment bounds has coefficient
\(t_it_j/(t_i+t_j)\le1/2\). Thus both alternatives permit the
same left side. The [implementation](unions.hpp) takes the
smaller of the two bounds for each common wall and maximizes
over the complete alternative list, including different walls.
A truncated list yields no comparison. The regression hides the
actual closing wall at each end of each edge of the stored chamber
and tests the resulting rows at the original centre.

On the seven-dimensional face there is also a version without
either hidden coordinate. Write \(R\) for the length of the one
removed displacement, and \(R_0\) for its proved upper bound. Then
\(Y\le R\le R_0\), so the comparison becomes
\[
 H-R\ \le\ \min\{r,\ 1-t+rc,\ ((1-t)R_0+rc)/t\}.
\]
For a common exit from the pair with contacts \(a\ge b\), the longer
step retains the wall with contact \(a\). If the squared projection
onto the other retained components is \(Q\), the squared projection
of the reverse tangent onto the closing normal is \(1-a^2-Q\).
On the pair it is \((1-a^2-Q)/(1-a^2)\). This supplies \(c\) by the
same return estimate. The separate-exit bound and the full list of
common alternatives from the [transverse calculation](shift.hpp)
still apply. A single supporting plane for
\(R\le\sqrt{1-\xi^\top C\xi}\) gives the row in visible heights.

## Using two slopes of the same closing wall

Consider again a ray with nonnegative coefficients \(\lambda_i\)
on selected unit duals at a vertex \(q\). Let \(w=sq-v\)
be an assigned closing wall of a selected direction \(i\).
Use any second selected direction \(j\), and put
\[
   k=U_i\cdot U_j,\qquad A_l=v\cdot U_l,\qquad
   x=\frac{A_i-kA_j}{(1-k^2)s},\quad
   y=\frac{A_j-kA_i}{(1-k^2)s}.
\]
These numbers are nonnegative. Indeed, subtracting the component
along \(U_j\) from \(U_i\) leaves a multiple of the dual in
the diagram with \(j\) removed. Interchanging \(i,j\) gives the
second assertion. The projection of \(v/s\) onto the plane of
the two directions is \(xU_i+yU_j\).

For any further wall \(d=tq-u\), \(t>0\), other than \(w\), put
\(V_l=u\cdot U_l/t\). Acuteness gives the additional restriction
\[
                       x V_i+y V_j\le 1 .
\]
In fact \(v\cdot u\le st\), and the two discarded projections
on the remaining incident normals have nonnegative product by
inverse positivity. A wall which closes none of the selected axes
is different from every assigned opposite used in this way.

Suppose the individual bounds on its slopes are \(V_l\le b_l\).
For \(x,y>0\) put \(D=x b_i+y b_j-1\). If \(D>0\) then
\[
 \sum_l\lambda_l V_l \le
 \sum_l\lambda_l b_l-D\min\{\lambda_i/x,\lambda_j/y\}.
\]
This follows by multiplying \(x(b_i-V_i)+y(b_j-V_j)\ge D\)
by the indicated minimum. One may first decrease \(x,y\)
to certified nonnegative lower bounds. The [ray calculation](ray_price.hpp)
takes the largest verified deduction. It retains every separate
closing-wall comparison and uses the same height inequality at
the resulting point. At the original vertex the upper limits may
come from a whole interval of candidate walls, but the deductions
use only assigned walls. The check includes a rectangle cut by
one line, with its exact extremum, and the earlier tests at the
vertices of the eight-dimensional example.

## Keeping the same four removed coordinates

On a face obtained by removing \(D_4\) or a terminal \(B_j\), all
the vertices of that face use the *same* removed normals. Denote
their Gram matrix by \(B\), put \(M=B^{-1}\), and write
\(\eta_i=F(n_i)\) for their heights. Write \(x\) for the visible
part of the displacement and \(\xi\) for its visible normal
heights at the original vertex. Put \(R^2=\eta^\top M\eta\).
With \(e\) the current test level on the visible face, \(l\)
a known visible floor and \(m\) the ambient floor, one has
\[
 A=\sqrt{\max(0,m-e)}\le R\le D=\sqrt{1-l},
 \qquad m\le R^2+|x|^2<1.
\]
Thus the observations made on any of the edges through any of the
known vertices can be added before eliminating \(\eta\). All have
the form
\[
                      h-v^\top\xi\le a^\top\eta .                \tag{1}
\]

* At a vertex \(q\) use a step in a restored direction or in two
  directions as in the [restored comparison](shift.hpp). In the
  original step inequality put the contributions of the removed
  duals on the right. If their coefficients are \(\lambda_i\)
  then \(a=M\lambda\). On the left remain \(F(q)\) less the
  step intercept and the contribution of the visible directions.
  These are affine in \(\xi\). A [chord](chord.hpp) for a single
  replacement gives a second lower bound on the same left side.
* If a projected unit normal \(w\) has one attachment at \(j\),
  the corresponding ambient height is
  \(f=\sigma F(w)-(M\eta)_j/2\). Use both \(0\le f\) and
  \(f\le11/20\). For two known attachments one may first bound
  \(f/\sigma+f'/\sigma'\) by the
  [two-wall comparison](wall.hpp). A perpendicular wall has
  \(\sigma=1\) and no subtracted term. All these inequalities
  still have form (1). For instance an upper bound \(b\) on the
  sum gives left side \(F(w)+F(w')-b\) and right side
  \((M\eta)_j/(2\sigma)+(M\eta)_{j'}/(2\sigma')\).
* Positivity gives \(0\le\eta_i\). By the triangle inequality
  \(R\le\sum_i\sqrt{M_{ii}}\,\eta_i\), and hence
  \((M\eta)_j\ge R\min_i M_{ji}/\sqrt{M_{ii}}\).
  In these lower estimates use either \(A\) or
  \[
                    \frac{m-U(\xi)+AD}{A+D},
  \]
  where \(U(\xi)\) is any affine upper bound for \(|x|^2\).
  Indeed \(R^2\le (A+D)R-AD\) on this interval. We use
  \(U=\sum_i \sqrt{C_{ii}}\,X_i^{\rm upper}\xi_i\)
  with the inverse \(C\) of the visible incident Gram matrix.

For any nonnegative combination of (1) keep the same letters for
its coefficients. The entire comparison reduces to
\[
 h-v^\top\xi\le \sqrt{a^\top B a}\,
                    \min\{D,\sqrt{1-|x|^2}\}.
\]
Use any tangent upper plane on the square root in \(x\). When
every \(a_i\le0\) the alternative right side
\(-A\min_i\big((-a_i)/\sqrt{M_{ii}}\big)\) also works, with the minimum
taken over the ratios. This follows from the same triangle
inequality. The [calculation](fibre.hpp) chooses weights by
coordinate ascent in at most four removed coordinates. The only
inputs to the final inequality are nonnegative dyadic weights
and outward bounds on (1). It is safe to retain only one proposed
observation in each group. No optimality of the weights is needed.

The [check](example.hpp) uses the actual \(D_4\) in the
eight-dimensional example. It identifies the same three leaves at
each vertex by the original normal numbers. It checks the separate
observations there against the actual four heights, and the sums in
the original coordinates using measured squared norms. It checks
the inverse identities for all four choices of removed diagram.

## Applying the reverse tangent comparison before projection

In the [ambient length test](original_steps.hpp) an edge in one of
the removed directions is an actual edge through a vertex of the
face. Its other endpoint can lie outside the face. Write \(D\)
for the set of ambient incident normals retained along that edge,
\(B_D\) for their Gram matrix, \(b\) for the contacts of its
closing unit normal \(w\) on \(D\), and
\[
               k=1-b^\top B_D^{-1}b .
\]
This is positive by sphericity at the other end. Put
\(a=B_D^{-1}b\ge0\). The reverse unit tangent there is
\((w+\sum_{i\in D}a_i n_i)/\sqrt{k}\). If \(F(w)\le c\) then
\[
 F(V)\le\frac{c+\sum_{i\in D}a_i f_i^{\rm upper}}{\sqrt{k}} .
\]
One may also use its projection on \(w\), of squared length \(k\),
or on \(w,n_i\) for \(b_i>0\), of squared length
\(k/(1-b_i^2)\). These give the earlier [two-dimensional
estimates](#pricing-an-edge-with-the-height-of-its-ambient-wall)
in the original dimension. For a known exterior wall whose
time is \(s\), axial coefficient \(a'\) and unit scale \(z\),
one can recover \(k=((a')^2-s^2)/z^2\) without a contact list.

The actual unit heights used in this comparison are at most
\(11/20\). For a visible direction its unit projected height
is another upper bound, since lifting multiplies by a factor at
most one and subtracts a nonnegative height. For a removed
direction \(j\), inverse positivity gives the additional bound
\(F(n_j)\le R^{\rm upper}/\sqrt{M_{jj}}\) in the notation above.
At a known vertex the height on a restored unit dual has one
visible part and one term in the removed heights. The latter
before division by the length of the full dual is between zero
and \(R^{\rm upper}\sqrt{M_{jj}}\) by Cauchy. These give intervals
for the two heights in the [difference comparison](#a-linear-comparison-at-a-vertex-away-from-the-maximum).

There are two passes over the same complete list. The first
supplies an ordinary geometric length lower bound. The second
returns only a bound for \(H-Y\). In it a proposed improvement
may be skipped if it cannot increase the largest difference
already seen, since \(\sqrt{1-t^2}\) bounds that difference.
An unfinished second pass adds no improvement. The resulting
row is eligible for the joint comparison (1). In the actual
eight-dimensional test the second pass uses the measured wall
height, concealing and then restoring the actual closing wall,
with two choices of initial length.

## Dividing by the time coordinate only once

Consider a vertex \(q\) obtained by replacing one or more of the
incident walls at \(p\). Let \(M\) be the matrix of its incident
unit normal columns, \(C=(M^\top M)^{-1}\) using the Lorentz product,
and \(s=-M^\top p\). Then
\[
 q=\frac{p+MCs}{T(s)},\qquad T(s)=\sqrt{1+s^\top Cs}.
\]
Taking \(f_i=F(M_i)\) gives \(F(q)=(1+s^\top Cf)/T(s)\).
For an exterior wall \(d\) its time at the new vertex is
\((c+s^\top Cb)/T(s)\), where \(c=-p\cdot d\) and \(b=-M^\top d\).
All entries of \(b,f,s\) and \(C\) are nonnegative.

Here is a small interval calculation useful when two lengths vary.
Hold the actual \(C,b,c\) fixed. On a box for \(s\), the minimum
of the last ratio occurs at a corner. Indeed, if it is at least
\(a\ge0\) at the corners, then \(c+s^\top Cb\ge aT(s)\)
throughout by convexity of \(T\). To obtain an upper bound choose
a fixed point \(u\) of the box and use
\[
                  T(s)\ge\frac{1+u^\top Cs}{T(u)} .
\]
The new ratio of affine functions with positive denominator has
its maximum at a corner as well. The argument can be repeated for
each actual \(C,b,c\) enclosed in the data. Varying all interval
inputs at a corner safely allows more choices.

The same rule bounds the individual coefficients
\(\beta_i(s)=(Cs)_i/T(s)\). Let \(d_i\) be lower bounds obtained
from all corners, and \(l_i\) any nonnegative lower bounds on
\(f_i\). Then
\[
 F(q)\ \ge\ \sum_i d_i f_i+
 \min_{v\text{ a corner}}\left(
  \frac{1}{T(v)}+\sum_i(\beta_i(v)-d_i)l_i\right).
\]
Apply the minimum principle to \(F(q)\) at the actual \(f\)
and bound the remainder separately at each corner. This gives
a linear constraint even when the variables on the left of the
original height comparison involve several moved walls.
The [calculation](vertex_ratios.hpp) uses up to three varying time
entries. The [positive check](example.hpp) widens the positive
entries at the known vertices independently, then tests the
coefficients, the affine lower bound, and the times of the exterior
walls with their original scale factors.

## Taking the sign before expanding a height

A normal stored at scale \(z>0\) has unit height \(f=(s-v^\top\xi)/z\).
For any interval coefficient \(c\) we use
\[
           c f \ \ge\ \inf(c/z)\,(s-v^\top\xi).
\]
Here \(s-v^\top\xi\) is nonnegative at the actual centre. Taking
the infimum first uses the same denominator on both terms of the
height. This applies with either sign of \(c\), including after
combining the contributions of the same wall in a comparison at
a [different vertex](shift.hpp) or on the [same removed normals](fibre.hpp).

When a wall changes, its unit contacts with retained original
normals are unchanged. On a dotted opening the only variable
original contact is the axial one \(1/y-\rho\). Thus whenever
one member of a pair is original the unit product can be taken
directly from the initial data. For a pair of replacements one
can intersect the unit contact interval with the Coxeter spectrum
before restoring the exterior scale. This uses the same Coxeter
angles as at the original vertex. The checks widen the scales
at both measured maxima in dimension eight and compare the lower
bounds for both signs with the actual heights. They also compare
the original contacts with those recovered after scaling.

## Raising the coefficients in a common height estimate

Consider the lower estimate at a moved vertex from the
[time ratios](vertex_ratios.hpp). The argument there shows that
\(F(q)\) is bounded below by the minimum, over corners \(v\) of
the box of times, of
\[
                      a_v+\sum_i b_{vi} f_i.
\]
Use lower bounds for \(a_v,b_{vi}\). The local heights satisfy
\(0\le l_i\le f_i\le u_i\). The initial estimate has the form
\(a+\sum_i d_i f_i\) with \(d_i\le\min_v b_{vi}\) and
\[
              L_v=a_v-a+\sum_i(b_{vi}-d_i)l_i\ \ge\ 0.
\]
To improve it, choose \(h_i\ge d_i\) satisfying the linear
inequalities with positive parts
\[
       \sum_i (h_i-b_{vi})_+ (u_i-l_i) \le L_v\qquad
                                    \text{for every }v.
\]
Then
\[
 F(q)\ \ge\ a+\sum_i d_i l_i+\sum_i h_i(f_i-l_i).
\]
Indeed, on subtracting this last expression from any corner
estimate, the largest possible loss on the intervals is precisely
the sum on the left of the inequalities. For a direct LP introduce
nonnegative variables majorizing \(h_i-b_{vi}\). One can instead
choose the coefficients successively, deducting the corresponding
amount from each available \(L_v\) after every choice. Negative
slack from an interval estimate stops the improvement.

The new coefficients are used only for this sum. The bounds for
each individual ratio are unchanged. Widening both the times
and the heights at the measured vertices of the eight-dimensional
example checks the resulting sum against the measured height.

## The energy floor at a different vertex

Fix the original maximum \(p\). In the current chamber let
\(F\) be the same height throughout, with \(F(p)=1\) and squared
Lorentz norm \(E-1\). In a projected comparison \(E\) is the
visible squared norm. Use its own established lower bound \(m\)
and put \(\delta=1-m\).

At a known vertex \(q\) put \(H=F(q)>0\), \(f_i=F(n_i)\)
for its incident unit normals and \(Y_i=F(U_i)\) for the
associated unit duals. With \(C\) the local inverse Gram matrix
write \(d_i=\sqrt{C_{ii}}\). Orthogonal decomposition at \(q\)
gives
\[
         \sum_i d_i f_iY_i=f^\top Cf=H^2+E-1\ge H^2-\delta .
\]
In particular
\[
          0\le A_i=f_i/H\le 1/d_i,\qquad
          0\le B_i=Y_i/H\le1 .
\]
The first bound uses positivity of the inverse, and the second
uses the norm of the spatial projection of the functional at \(q\).

Bound \(H\) in an interval \([l,u]\) using \(H\le1\), the
[time ratios](vertex_ratios.hpp) and \(H=(1+a^\top f)/T\)
with \(a=Cs\ge0\) and \(T=\sqrt{1+s^\top Cs}\).
In \(A_i=T f_i/(1+a^\top f)\) the fraction increases in \(f_i\)
and decreases in every other \(f_j\). Thus one can use the same
endpoint of the interval for \(f_i\) in both places.
The linear relation \(B_i=\sum_j C_{ij}A_j/d_i\) gives bounds
on the second factor.

Here are two more ways to tighten those bounds.

* On a step of tangent at least \(t>0\), the initial segment
  gives \(H-tY_i\le\sqrt{1-t^2}\). Hence
  \(B_i\ge(1-\sqrt{1-t^2}/l)/t\).
* For another wall \(w=bq-\sum_j v_j n_j\) at known scale
  \(z>0\), put \(k=v_i/d_i\). Then
  \[
   k B_i=b-\frac{z F(w/z)}{H}
              -\sum_j (v_j-k C_{ij}/d_i) A_j .
  \]
  The coefficients under the sum are nonnegative by deleting
  \(i\) from the incident Gram. Lower bounds on the subtracted
  terms yield an upper bound for \(B_i\) when \(k>0\).

For any rectangle \([a,b]\times[c,d]\) the product satisfies
\(XY\le aY+dX-ad\) and \(XY\le bY+cX-bc\). Thus either
upper bound for \(A_iB_i\), multiplied by \(H\), is linear in
the original heights. Use one for each term in
\[
  \sum_i d_i H A_iB_i \ \ge\ H-\frac{\delta}{H}
  \ \ge\ \left(1+\frac{\delta}{lu}\right)H
                       -\delta\left(\frac1l+\frac1u\right).
\]
The second bound is the chord of a concave function.
Alternatively, use the rectangles for \(f_i,Y_i\) directly
and put \(2vH-v^2-\delta\) on the right for any scalar \(v\).

The [implementation](vertex_energy.hpp) uses a proposed centre
only to choose between valid affine bounds and to select \(v\).
The [check](example.hpp) widens every incident height independently
at the vertices of the eight-dimensional example. Both types of
row are tested against the actual heights, using the measured
energy floor for that centre.

## Computing a step from its projected square

At a vertex \(q\), use the incident unit normals, inverse Gram
matrix \(C\), unit duals \(U_i\) and \(D_i=C_{ii}\). For an exterior
unit wall \(w=sq-v\), put \(b_j=-w\cdot n_j\) and
\(A_i=(Cb)_i/\sqrt{D_i}\). All contacts are nonnegative.
The same quantities give both
\[
 s^2=b^\top Cb-1,\qquad
 k_i=1-b_{-i}^{\top}
      \left(C_{-i,-i}-\frac{C_{-i,i}C_{i,-i}}{D_i}\right)b_{-i}
     =A_i^2-s^2 .
\]
In fact the matrix in parentheses is the inverse Gram on the other
normals. The vector remaining after their removal is \(s q-A_iU_i\),
of square \(k_i\). This explains why the contact at \(i\) can be
ignored when computing the sign. The wall closes this axis when
\(k_i>0\) and gives a shadow when \(k_i<0\). The null case would
give a feasible ideal point.

For \(a=A_i^2,\ u=s^2\) the lower tangent supplied by the wall
has square
\[
 \begin{array}{ll}
    u/(u+k_i)=1-k_i/a,& k_i>0,\\[2pt]
    1+k_i/u=a/(a-k_i),& k_i<0 .
 \end{array}
\]
Both expressions on each line increase with the squared coordinate
used in them. Thus the two lower endpoints and an upper bound on
\(|k_i|\) give two lower estimates. Use their maximum for that sign,
and the smaller estimate over all possible signs. At zero the
continuous value is one. When \(k_i>0\) throughout, we also have an
upper bound on the actual edge tangent using the upper \(u\) and
lower \(k_i\). This improves the upper bound on the normalized
dual height in the [energy comparison](vertex_energy.hpp).

The [calculation](vertex_steps.hpp) first divides out the stored
scale. At the ends of the contact intervals it uses the same
Coxeter spectrum as in the original chamber, including the unbounded
range. A change of vertex never changes a known contact with an
original wall. Both computations of \(s^2\) and of \(k_i\) may be
intersected. Uncertain signs are kept, and a comparison with poorly
separated denominators can be omitted. The example check widens the
time and the axial entries independently, then compares both the
signed squares and the steps with the actual data. It also tests
the height inequalities at the new vertices.

## A closing wall can change its direction

At the original vertex, a wall \(w\) closes a specified set of
directions. Replacing some of the incident normals changes the
dual frame. In particular \(w\) may now close a direction at
which it cast only a shadow before. For example, a bond of
label at least seven cannot have a neighbour at a spherical
vertex. If its two neighbours are both removed then the same
bond is allowed as an isolated component.

The [vertex calculation](shift.hpp) can follow another known
wall in this situation. It tests the new incident set by its
full Gram matrix. When this is positive definite, project \(p\)
off these \(n\) normals. The inverse Gram is nonnegative and the
projection adds nonnegative multiples of the normals to \(p\).
Its Lorentz square is at most \(-1\), and all the other original
wall inequalities hold by acuteness. Normalizing gives the unique
finite vertex with these incident walls. Thus the inequalities
there concern the same centre, even if a proposed route to that
vertex was ambiguous. The test uses only original walls and the
opposites already selected at \(p\).

For efficiency one may skip a change of direction if the opening
is disjoint from its original wall and that wall would remain.
One may also stop following changes or consider only one order
for each resulting set. These are additional comparisons at known
vertices. The domain of the original assignments is unchanged.
The test on the eight-dimensional example checks the additional
rows with both the measured data and wider intervals.

## Passing an orthogonality test to the face

Write \(w_i\) for the wall at the other end of the edge
obtained by releasing the old wall \(n_i\). Remove a set
\(S\) of other normals through the maximum, giving one of the
Coxeter faces used in the comparison. The entire edge survives.
At its other end \(w_i\) meets the face in a facet, so the
orthogonal projection of \(w_i\) off the span of \(S\) has
positive square. Write its length as \(\sigma>0\).

Now let \(n_j\) be any surviving old wall perpendicular to
\(S\). For the projected unit opposite \(w_i'\) we have
\[
       -w_i'\cdot n_j=(-w_i\cdot n_j)/\sigma.
\]
Consequently the same two alternatives, zero and positive
contact, apply before and after projection. This requires no
lower bound on \(\sigma\). It does not transfer the value of
a positive contact. In particular no restriction on the bonds
from \(w_i\) to \(S\) is needed.

In \(D_9+A_1\) the terminal \(D_4\) leaves \(B_5+A_1\).
The first chain normal and the singleton are perpendicular
to \(D_4\). For example the two tests on \(w_1,n_{10}\) and
\(w_2,n_1\) become the tests on \(w'_1,n_6\) and \(w'_2,n_1\).
The [scope audit](../../../scripts/check_compact_energy_scope.py)
checks perpendicularity from the original Gram matrix. To combine
records with different sources both indices must be fixed by the
permitted symmetries, and the split and numbering code must agree.
