# Comparing at another vertex with the original functional

Use the notation of the [shared-wall calculation](coverage.md).
These comparisons are proposed geometric inputs pending review.

## The same linear inequality at any corner

Take any \(n\) actual walls with positive definite Gram \(B\), with
unit normals \(d_j\). Write \(s_j=-p\cdot d_j\), \(C=B^{-1}\),
\(\lambda=Cs\), \(c=\sqrt{1+s^\top Cs}\). The point
\[
     q=(p+\textstyle\sum_j\lambda_j d_j)/c
\]
is on all these walls. It is a future unit vector and belongs to the
chamber by inverse positivity and acuteness, so it is their common
vertex. Put \(H=F(q)\), \(f_j=F(d_j)\), and let \(U_j\) be the unit
duals of this new diagram, with \(Y_j=F(U_j)\). In particular
\[
 H=(1+\lambda^\top f)/c,\qquad
 Y_j=(Cf)_j/\sqrt{C_{jj}} .
\]
Both are linear expressions in the old heights with a possible constant
term. The displacement \((q-\ell U)/\sqrt{1-\ell^2}\), with \(U\) a
unit tangent and \(0\le\ell<1\), gives
\[
                 H\le\sqrt{1-\ell^2}+\ell F(U).                    \tag{1}
\]
The same holds for every shorter step along that direction by convexity
of the chamber. Equivalently one can use concavity of the right-hand
side and \(H\le1\). We do not assume that \(q\) is farthest.

Every known normal \(w\) outside this vertex has a positive time
\(-q\cdot w\). Write it as \(s_w q-\sum v_i d_i\), with
\(v=C(-w\cdot d_i)_i\). As at the original vertex the length on
axis \(i\) is bounded below by the lesser of
\(v_i/(s_w\sqrt{C_{ii}})\) and its reciprocal, with value zero if
the numerator vanishes. When the ratio is above one the wall actually
closes the axis. Apply (1) to every such shadow.

## Two different opposites

Suppose that \(i,j\) have different closing walls and
\(k=U_i\cdot U_j>0\). The [two-wall construction](../compact_projection.md#releasing-two-directions)
gives a feasible step of length at least
\(t=\sqrt{2k/(1+k)}\) in the cone of \(U_i,U_j\).
This construction checks the original walls and uses no maximality.
The restriction of \(F\) to that plane is represented by
\(\alpha U_i+\beta U_j\) with \(\alpha,\beta\ge0\). Indeed projection
off the other incident normals gives these coordinates by inverse
positivity and \(f_j\ge0\). Every unit vector in this plane has
\(F\)-value at most \(\alpha+\beta=(Y_i+Y_j)/(1+k)\). Hence
\[
                 H\le\sqrt{1-t^2}+\frac{t}{1+k}(Y_i+Y_j).         \tag{2}
\]
A smaller nonnegative lower bound on \(k\) is also valid by taking
the corresponding shorter step in (1) and increasing \(1/(1+k)\).

If the two axes can have a common opposite, let \(a,b\) be lower
bounds on the respective tangents in that case. Average (1) on the
two axes with weights \(b/(a+b),a/(a+b)\), when the sum is positive.
The result has intercept
\((b\sqrt{1-a^2}+a\sqrt{1-b^2})/(a+b)\) and coefficient \(ab/(a+b)\)
on \(Y_i+Y_j\). Taking the larger intercept and the larger coefficient
between this row and (2) is valid since the two heights are positive.

## Bounding the remaining contacts

Known walls are tested separately before considering a further wall.
Its contacts on deleting \(i\) have at most one positive entry in
each connected component, and the retained cost is below one.
Use the same parameterization and complete finite-label range as at
the [original vertex](coverage.md#complete-contact-domain), with
\(B,C\) in place of \(G,G^{-1}\). Omit choices that miss the contact
spectrum of a known wall or close an axis already assigned to a known
wall. If a known outside wall has exactly zero spatial product with
a candidate, their strictly positive times force a contact of at least
one half in unit scale. In a disjoint axial contact the unknown wall
can close no other axis. An upper bound on its compact parameter
\(y\) follows directly by the positive-root test with \(g=0\), from
acuteness with every known wall. Its tangent is
\(\sqrt{1-(1-q_i)y^2/C_{ii}}\), where \(q_i\) is the retained cost.
All bounds are weakened when a contact, a component or a numerical
sign cannot be decided. A local work limit in the optional endpoint
comparison restores the unconditional axis bound and allows all ties.

## One displacement on a whole component

Let \(D\) be a component of the new diagram, or a set of its dual
directions. Join these directions by a tree with all edge correlations
at least \(k>0\). If their closing walls are not all the same, some
edge has distinct opposites and gives the step in (2). Otherwise the
same wall closes all directions in \(D\). This is impossible above
order four by the Lannér argument. In smaller orders use the preceding
contact test at one axis, retaining every wall which could close the
entire set. For each such possibility take the largest of its lower
tangent bounds on the set. Their minimum, capped by \(\sqrt{2k/(1+k)}\),
is a guaranteed length \(t\) for some displacement in the span of the
directions. The empty minimum leaves the distinct-wall length.

Write \(L\) for this span. For any future unit timelike \(Z\perp L\),
the norm of \(F\) restricted to \(L\) is at most \(F(Z)\). Indeed the
tangent part of the timelike vector representing \(F\), in \(Z^\perp\),
has squared length \(F(Z)^2-(1-E)\). Thus another linear comparison is
\[
                       H\le\sqrt{1-t^2}+t F(Z).                   \tag{3}
\]
For a component all of whose incident normals are unchanged, its span
is in \(p^\perp\). An old axis \(U\) whose normal was removed is
perpendicular to it. One may use
\(Z=(p-aU)/\sqrt{1-a^2}\) for any \(0\le a<1\).
Likewise an axis \(U_j\) of a different new component gives
\(Z=(q-aU_j)/\sqrt{1-a^2}\). These test vectors need not belong
to the polytope. Their only use is the timelike inequality just proved.
For a full component the triangle inequality also gives the upper
bound \(\sum_{j\in D}\sqrt{C_{jj}}f_j\) on the restricted norm,
by expanding the projected functional in its dual basis.

### Choosing a timelike direction by a small cone problem

The following version of (3) works for any subset \(T\) of the
directions at \(q\), including subsets whose span changes when the
vertex changes. Suppose that some displacement in their span has
tangent at least \(t\). Denote the incident unit normals by \(m_i\)
and their heights by \(f_i=F(m_i)\). Put \(S=T^c\) and let \(B_S\)
be the principal Gram matrix on \(S\). For every \(c\) with
\(c^\top B_S c<1\), take
\[
             Z_c=\frac{q-\sum_{i\in S} c_i m_i}
                             {\sqrt{1-c^\top B_S c}}.
\]
The numerator has negative norm and product \(-1\) with \(q\).
Each summand is orthogonal to the duals indexed by \(T\). Thus (3)
gives the linear inequality
\[
       H\le\sqrt{1-t^2}
                  + t\frac{H-c^\top f_S}{\sqrt{1-c^\top B_S c}}.  \tag{4}
\]
No point \(Z_c\) needs to lie in the chamber.

These inequalities have a simple interpretation. Since the representing
vector of \(F\) is timelike, \(H^2>f_S^\top B_S^{-1} f_S\). The
minimum of the fraction in (4) is
\(\sqrt{H^2-f_S^\top B_S^{-1} f_S}\), by taking
\(c=B_S^{-1}f_S/H\), or by the reverse Lorentz Cauchy inequality.
Equivalently, for \(t>0\) the family imposes
\[
       f_S^\top B_S^{-1} f_S+
       \frac{(\max\{0,H-\sqrt{1-t^2}\})^2}{t^2}\ \le\ H^2 .
\]
This is a second-order cone constraint in the heights for fixed metric
data. The checker uses a tentative vector of heights only to choose
one dyadic vector \(c\). It then proves \(c^\top B_S c<1\) for the
entire parameter box using outward intervals before taking (4).
Rounding the multiplier of \(H-c^\top f_S\) up is valid since
this difference is positive for every actual centre.

To obtain useful sets \(T\), connect the duals at \(q\) in order of
decreasing lower bound \(k>0\) on their correlations. When two groups
are joined, the new group contains a spanning tree with correlations
at least \(k\). For five or more directions no single opposite can
close all of them. The union of this opposite and the incident walls
would have a minimal nonspherical subset containing all five directions
and the opposite, contrary to the Lannér bound. One may use a smaller
group when distinct closing walls are already certified. In either case
a tree edge has distinct opposites. Use \(t=\sqrt{2k/(1+k)}\) in (4).
This gives a family of tests requiring only one ordering of the known
inner products and the original height functional.

## An exit shared by a whole face

Let \(D\) be a connected spherical diagram that admits no larger
connected spherical diagram as an extension. The checker uses
\(H_4,F_4\) and \(I_2(m)\), \(m\ge6\). On its common face every
other incident wall at each vertex is perpendicular to \(D\).
Thus its unit duals \(U_i\) are the same at **every** vertex of this
face, and the edges in (1) along \(-U_i\) exist there.

For a fixed \(i\) let \(B_0\) denote the squared norm of the component
in the span of \(D\) of the spatial part of the unit opposite.
Let \(u\) be its retained cost on \(D\setminus\{i\}\), and \(v\)
the other retained cost. The squared tangent is
\[
                 \frac{B_0-1+v}{B_0-u}.
\]
Some node \(j\) of \(D\) must be contacted. With \(C\) now the
inverse of the Gram of \(D\), this implies
\[
       B_0\ge C_{jj}/4,\qquad
       u\ge(C_{jj}-C_{ij}^2/C_{ii})/4 .
\]
The second estimate uses the inverse after deletion of \(i\).
When \(B_0>1\), omitting \(v\) gives a lower bound increasing in
\(B_0\) and \(u\) for \(u<1\). In \(I_2(6)\) both diagonals are four.
In \(F_4\) the diagonals are \(4,12,12,4\).
A lone simple contact at a node with diagonal four gives an affine
subdiagram and is impossible. A second contact or a heavier contact
therefore permits \(B_0\ge2\) at such a node. Minimizing the lower
bounds over \(j\) gives a fixed tangent floor \(t_i\). For instance
at the five end of \(H_4\) we recover the
[exit estimate](../compact_terminal_distances.md#leaving-a-coxeter-face-in-a-perpendicular-direction)
with \(t_i^2=\phi/(\phi+5/8)\).

Now (1) holds with \(H=F(Y)\) at every vertex \(Y\) of the face.
It holds throughout the face by convexity. Sources of test points
include the normalized projection of \(p\) onto the face and the
normalization of any other actual wall after it becomes timelike
upon clearing \(D\). Such a projected wall is a positive combination
of actual normals. Its product with the original wall is its Lorentz square,
which is strictly negative, with all other products nonpositive. Hence
the test checks every wall. When a point lies on two such faces,
either exit can be used.

Finally, if the face is Coxeter of dimension \(d\) with a radius floor
\(b_d\), any unit \(W\) in the span of \(D\) satisfies
\(F(W)\le\sqrt{1-b_d}\max_Y F(Y)\) by the
[normal projection estimate](../compact_terminal_distances.md#leaving-a-coxeter-face-in-a-perpendicular-direction).
One may substitute each exit bound for this maximum.
All the recognized diagrams meet the hypotheses of the Coxeter face
theorem. The two-dimensional comparisons at other corners use only
acuteness and do not require that the corresponding polygon be Coxeter.

### A uniform estimate on the unbounded dihedral labels

For an actual pair of label \(m\ge7\) write \(k=\cos(\pi/m)\) and
\(g=1/(4(1-k^2))\). At the maximum on its face there is an exit of
squared tangent at least
\[
                f=\frac{g-1}{g-1/4}=1-3(1-k^2)/k^2.
\]
For distinct closing walls this follows from the two-direction
construction with \(2k/(1+k)\ge f\). For equal walls release the
axis retaining a positive contact and use \(B_0\ge g,\ u\ge1/4\)
above. The floor increases with \(k\), so the lower end of an interval
suffices even if its upper end is one. With \(t=\sqrt f\),
\(d=\sqrt{1-b_{n-2}}\), the norm \(r\) of the projection onto the
two normals and the face maximum \(H\) satisfy
\[
            r\le d H,\qquad H\le\sqrt{1-t^2}+tr,\qquad
            r\le\frac{d\sqrt{1-t^2}}{1-dt}.
\]
This supplements \(r^2\le e-b_{n-2}\). For every \(v\ge0\) and
actual unit normals \(a,b\) we get
\(F(a)+vF(b)\le r\sqrt{1+v^2-2vk}\). The code takes
\(v=1\) and the combinations \(a+k_0b,\ b+k_0a\) with a
lower bound \(k_0\) for \(k\), using \(k_0\) also on the right.

### Checking whether an edge can be continued

Sometimes the contacts at the first corner allow a narrow interval
of lengths. A further check uses the requirement that **every** edge
at the next corner \(q\) has another endpoint. Apply it only when
each known outside wall is proved not to close the chosen direction
\(i\) at \(q\). The required wall is then distinct from every wall
known so far.

Use \(B\) for the Gram at \(q\), \(C=B^{-1}\), \(S=i^c\), and
\(M\) for the inverse restricted to \(S\) and extended by zero.
A prospective scaled wall \(a=sq-\sum v_j m_j\), with \(a^2=z^2\),
has contacts \(u=- (a\cdot m_j)_j\). The other endpoint is spherical,
so the retained finite contacts \(b\) in unit scale meet each
connected component on \(S\) at most once and \(b^\top M b<1\).
Put \(R=Mb,\ \rho=(Cb)_i/C_{ii},\ k=1-b^\top M b\).
For the finite opening contact \(\mu\) take
\[
 z=1,\qquad u=b+\mu e_i,\qquad
 v=(\mu+\rho)C e_i+R,\qquad s^2=C_{ii}(\mu+\rho)^2-k.
\]
For a dotted opening \(\mu>1\) take \(y=1/(\mu+\rho)\), giving
\[
 z=y,\qquad u=yb+(1-y\rho)e_i,\qquad
 v=C e_i+yR,\qquad s^2=C_{ii}-k y^2.
\]
These formulas follow by block inversion. There is no assumption
on the number of components whose directions might have the same
opposite at this new corner. The chamber need only have a farthest
vertex at the original \(p\).

For a known outside wall \(w=s_w q-\sum v_{wj} m_j\) of scale \(z_w\),
require \(ss_w-u^\top v_w\) to be in \(zz_w\) times the contact spectrum.
On the dotted interval the nonnegative-product-magnitude condition
gives the same positive-root bound as at \(p\). A new wall cannot
close any axis whose closing wall is already known. For each remaining
alternative impose (1) on all its shadows and endpoints, and impose
the bounds on \(sH-v^\top f=F(a)\), including the applicable
two-wall bounds. If a nonnegative combination excludes every
alternative on one unfilled axis, the original choice is impossible.
When the local work limit interrupts the check the direction retains
a possible continuation. The [checker](extension.hpp) uses finite
cosine intervals and the entire dotted ray in this comparison.
