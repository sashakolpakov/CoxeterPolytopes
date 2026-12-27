# How many sides can be close to a projected centre?

These [proposed rows](compact_angular_near_walls.py) use the same
compact chamber, common interior vector \(z\) and positive scale as
the [weighted face counts](compact_angular_weighted.md). They apply
to dimensions nine and ten and to the dimension-eight control.
No restriction is placed on the labels, distances or number of walls.
No new coordinates are needed. The estimates apply to every face
without assuming it is itself Coxeter. Independent review is pending.

## Two small sets of walls

At **any** point \(x\) of the closed chamber, write \(h_i=-x\cdot n_i\)
for the height of the outward unit wall normal \(n_i\). A wall is
small if \(h_i^2<s=1/400\) and near if \(h_i^2<t=1/70\). When a
set of walls has \(h_i^2<u\), every nonzero nonnegative vector \(v\)
on that set satisfies
\[
                -v^\top Gv\le\left(\sum_i v_i h_i\right)^2
                       <u\left(\sum_i v_i\right)^2.              \tag{1}
\]
This follows by projection to the Euclidean tangent space at \(x\).
We use the [contact signs and null vector test](compact_angular_contact_floor.md#contact-signs)
for the original walls. In particular, no principal Gram matrix
admits a strictly positive null vector.

**Near walls form a forest of at most \(n+2\) nodes.** A shortest
cycle of length \(q\le5\) is either a simple affine cycle or has
\(-\mathbf1^\top G\mathbf1\ge\sqrt2-1>q^2/70\). A shortest cycle
of length at least six is also impossible. Indeed the
[four- and five-node tests](compact_angular_contact_floor.md#a-short-list-of-possible-active-graphs)
apply on that cycle by (1). A contact at least \(9/10\) is impossible
using weights \(3,4,2,1\). A six with an adjacent edge gives the
null triple or the forbidden three-node estimate. The two ends of
a five would have distinct external neighbors and a fifth node
adjacent to that set, excluded by weights \(4,4,2,2,1\).
A four would lie internally on a five-node induced path with
the positive null vector described there, or on a shorter subpath
with fours at both ends. The all-simple cycle also fails the null
vector test. None of these arguments uses maximality of the ball.

Every singular connected principal block has a negative eigenvalue.
Indeed its least eigenvalue has an entrywise positive eigenvector,
by taking absolute values in a minimizing Rayleigh quotient and
propagating positivity along the edges. The least eigenvalue cannot
be zero. Thus only one component can be singular by Lorentz signature.
In a tree a nonzero Gram-kernel vector has no zero entries. The
components on its nonzero support each have singular Gram, hence
each has a negative direction and there is only one. A zero node
adjacent to this connected support would have exactly one neighbor
there, contradicting its zero equation. Consequently the kernel
on a tree has dimension at most one. The full Gram rank is at most
\(n+1\), proving the bound.

**Small walls number at most \(n\), or at most \(n+1\) with a
disjoint pair.** Suppose first that they meet pairwise. A minimal
empty intersection among them would give \(h_i^2\ge1/400\) for
some member, by (1) and the
[small diagram weight bounds](compact_inradius_moments.md#a-separate-volume-floor-for-every-face).
Those bounds use only the ambient normals and a common upper bound
on the heights. Thus they have a common point and are independent in its
Euclidean tangent space. If two small walls are disjoint, their
contact exceeds one. A further small wall attached to either end
would give \(-v^\top Gv\ge1>25/400\) with weights \(2,2,1\).
Hence the pair is an isolated indefinite block. Its orthogonal
complement is positive definite of dimension \(n-1\), and the
other walls there are independent by the null vector test.

## Restriction to one face

For a \(d\)-face \(F\), \(d\ge2\), project \(z\) to the Lorentz
span of \(F\), obtaining \(z_F\). Put \(W_F=-z_F^2\) and
\(x=z_F/\sqrt{W_F}\). Projection adds a nonnegative combination
of the retaining normals by inverse positivity. Hence \(x\)
satisfies all original inequalities and lies in the relative
interior of \(F\). For a side \(Y\) of \(F\) let \(\nu_Y\) be
its intrinsic outward unit normal, and put
\[
             a_Y=-x\cdot\nu_Y,\qquad W_Y=(1+a_Y^2)W_F .
\]
The projected additional wall normal before normalization has
length at most one. Its ambient height at \(x\) is therefore at
most \(a_Y\). The \(n-d\) retaining walls have zero height.
Calling a side small or near by the same thresholds on \(a_Y^2\)
gives at most \(d+2\) near sides and at most \(d\) small sides
unless there is a disjoint pair, in which case at most \(d+1\)
are small. Any ambient disjoint pair in this argument is a pair
of sides, since every retainer meets all the additional walls.

Let \(G\) be a \(g\)-subface of \(F\) with \(0\le g<d\).
Its \(j=d-g\) incident sides determine it by simplicity. The
inverse of their intrinsic Gram is entrywise at least the identity.
Indeed this Gram is positive definite with unit diagonal and
nonpositive off-diagonals, the latter by Schur complementation
on the retainers. The inverse is the nonnegative geometric series
in the contact matrix. Consequently
\[
                 W_G-W_F\ge W_F\sum_{Y\supseteq G}a_Y^2,         \tag{2}
\]
where the sum runs over the sides of \(F\) through \(G\).

At most \(A_{dg}\) subfaces have only small incident sides,
and at most \(B_{dg}\) have only near incident sides, where
\[
\begin{aligned}
 A_{dg}&=\binom{d+1}{g+1}-\binom{d-1}{g+1},\\
 B_{dg}&=\binom{d+2}{g+2}-\binom{p}{g+2}-\binom{d+2-p}{g+2},
                 \qquad p=\lfloor(d+2)/2\rfloor .
\end{aligned}
\]
For \(A_{dg}\), from \(d+1\) small sides omit the subsets
containing a particular disjoint pair. With fewer sides the
bound still holds, since all subsets of \(d\) sides avoid a
pair including one extra formal side.

If there are \(d+2\) near sides, their original normals together
with the retainers are \(n+2\) vectors in dimension \(n+1\).
Split a dependence into two equal positive combinations. There
are both signs by evaluation at an interior point. Their common
vector is nonzero and has nonpositive square by the contact signs
between the two disjoint supports. Thus neither support can have
a common point, since the tangent space there is positive definite.
After removing the retainers, both supports still include a side.
The \(g+2\) omitted sides for any all-near subface must include
at least one side of each support. Assign unused sides arbitrarily
to either support. This only enlarges the possibilities. The count
is largest for a balanced split by convexity of \(\binom{k}{g+2}\)
in the integer \(k\). With at most \(d+1\) near sides use a split
of sizes \(1,d+1\) with a formal extra side in the singleton part.
Every omitted set then contains this side and at least one other.

Putting \(f=f_g(F)\), we deduce
\[
   \sum_{G\subset F,\ \dim G=g}(W_G-W_F)
       \ge W_F\left[s(f-A_{dg})_+ +(t-s)(f-B_{dg})_+\right].    \tag{3}
\]
This counts the two layers of the same heights. The second term
only charges the increment from \(s\) to \(t\).

## Marking a vertex

Each side of \(F\) has at most four fifths of its vertices. Each
vertex in the side has exactly one outgoing edge in \(F\), and at
any outside vertex at most four edges enter that side by the
[simplex group bound](compact_angular_groups.md#partition-the-directions)
on the original chamber. Thus in the sum over vertices of \(F\)
the mean number of incident sides that are not small is at least
\((d-1)/5\). With \(d+1\) small sides use the disjoint pair, which
together have at most the full vertex count, and \(4/5\) for each
of the other \(d-1\). The mean number outside the near set is
at least \(\max(0,d-8)/5\).

At a vertex each incident side occurs in \(\binom{d-1}g\)
of the \(\binom d g\) choices of a \(g\)-subface through it.
Summing (2) with a vertex marked therefore gives
\[
 \sum_{G\subset F,\ \dim G=g} f_0(G)W_G
 \ \ge\
 \left[\binom d g+\binom{d-1}g
          \frac{s(d-1)+(t-s)\max(0,d-8)}5\right]f_0(F)W_F.       \tag{4}
\]

## Larger side counts

For \(m=f_{d-1}(F)\) and \(U=\sum_Y a_Y^2\), the left side of
(3) at \(g=d-1\) equals \(W_F U\). We give additional affine
lower bounds for \(U\), valid without a bound on \(m\).
Write \(e_i\) for the unit tangent projection at \(x\) of a side
normal \(\nu_i\), \(u_i=a_i/\sqrt{1+a_i^2}\) and
\(r_{ij}=e_i\cdot e_j\). The contact signs give
\[
               -1\le r_{ij}\le u_i u_j\qquad(i\ne j).
\]
Set \(A=\sum e_i\), \(B=\sum u_i^2e_i\). The Gram of the \(e_i\)
has rank at most \(d\) and trace \(m\). Therefore
\[
 m^2/d+\|A\|^2
   \le \sum_{i,j}r_{ij}(1+r_{ij})
   \le 2m+(m-2)\sum_i u_i^2+A\cdot B .
\]
For the upper bound use \(r_{ij}\le(u_i^2+u_j^2)/2\) off the
diagonal. Completing the square leaves at most
\(\|B\|^2/4\le m\sum_i u_i^4/4\) in addition to the first two
terms. Since \(m\ge3\), \(m/4\le m-2\). Also
\(u_i^2+u_i^4\le a_i^2\). Thus \((m-2)U\ge m^2/d-2m\), giving
the first affine bound \(U\ge m/d-2\) by nonnegativity.

For a second estimate, the spherical caps about \(e_i\) with
angular radii \(\alpha_i=\arcsin(1/\sqrt{2(1+a_i^2)})\) have
disjoint interiors. Indeed
\[
 \cos(\alpha_i+\alpha_j)
   =\frac{\sqrt{(1+u_i^2)(1+u_j^2)}
              -\sqrt{(1-u_i^2)(1-u_j^2)}}2\ge u_i u_j.
\]
After squaring, the last inequality follows from
\((u_i\sqrt{1-u_j^2}-u_j\sqrt{1-u_i^2})^2\ge0\).
Write \(I_d=\int_0^\pi\sin^{d-2}v\,dv\). The fraction of the
sphere covered by cap \(i\) is bounded below by
\[
 \frac{1}{I_d}\int_0^{\sin\alpha_i}v^{d-2}(1+v^2/2)\,dv
   =\sum_{j=0}^1 \frac{c_j(1+a_i^2)^{-k_j/2}}
                    {I_d k_j\,2^{k_j/2}},
 \qquad k_j=d-1+2j,\quad (c_0,c_1)=(1,1/2).
\]
This uses \((1-v^2)^{-1/2}\ge1+v^2/2\). Decrease the coefficients
using \(1/\sqrt2\ge70/99\), \(I_2=\pi\le22/7\), \(I_3=2\)
and \(I_d=(d-3)I_{d-2}/(d-2)\). Take affine tangents of the
resulting convex functions of \(a_i^2\) at \(1+a_i^2=T^2\),
for \(T=1,3/2\). If their sum is \(a-b a_i^2\), cap packing
gives \(U\ge (a/b)m-1/b\). Round the slope down and the
subtracted constant up to multiples of \(10^{-4}\).

## Linear forms and checks

Let \(S_{m,g}\) be the [walk counts](compact_angular_weighted.md)
of \(g\)-faces in \(m\)-faces. They include the ordinary term
at \(m=n\). In a proper support use the vertex column at \(g=0\)
and \(m/2\) times that column at \(g=1\). Simplicity gives
\[
 D_{dg}=\sum_{\dim F=d}W_F f_g(F)
       =\sum_{m=d}^n\binom{m-g}{d-g}S_{m,g}.
\]
The weight at \(F\) is the sum of the walk weights of all supports
containing it, so each summand counts the intervening \(d\)-faces.
Summing (3) gives left side
\(\binom{n-g}{d-g}D_{gg}-D_{dg}\). Take either the first term on
the right or both, dropping the positive parts. In (4) the summed
left side is \(\binom{n-g}{d-g}D_{g0}\) and the right side uses
\(D_{d0}\).

For \(d\ge3\) the ordinary and walk copies of the face identities
also give the weighted \(g\)-vectors of the \(d\)-faces in each
surplus class \(r=\min(m-d,d)\ge3\). Sum over all containing
supports, with no multiplicity beyond that in the stored columns.
On each face the count \(f_g(F)\) is
\(\sum_i g_i\sum_{\ell=i}^{d-i}\binom{\ell}g\), by symmetry of
the \(h\)-vector. In the bounded classes \(g_1=(r-1)g_0\). In
the final class use the actual \(g_1\). We use the first layer
of (3) in these classes, adding the second when the first two
terms evaluated at the lower surplus already reach \(B_{dg}\).
This is a choice between two valid rows. In additional side rows
replace the price of the final class by one of the three affine
bounds on \(U\). Classes below surplus three may be omitted from
these right sides by nonnegativity of the left side on each
face. For \(d=2\) use the three bounds on all polygons directly.

The control uses the exact dimension-eight incenter, computes
all projection heights in the quadratic field, and inverts them
on the face lattice to recover the walk weights. It compares
each \(D_{dg}\) against the direct incidence count, checks both
near-side and all-near subface limits, and evaluates every emitted
dimension-eight row. This control concerns the new inequalities.
It does not apply the dimension-nine inradius theorem to the
eight-dimensional chamber. The terms of (3) and (4) on proper
faces can survive at vanishing ordinary mass, but no dimension
exclusion follows from the construction alone.
