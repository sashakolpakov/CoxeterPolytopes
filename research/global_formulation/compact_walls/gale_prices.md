# Linear prices for a wall missing all old edges

This is a proposed way of deriving rows in the
[local energy program](linear_program.md). It uses the full original
chamber at its chosen maximum, including the original normalizations of
all its walls. It requires source review. The pointwise bound below
does not by itself exclude any dimension.

## The relation on two exterior walls

[McLeod, Sections 2–4](https://arxiv.org/pdf/2608.02894v2) uses a
Gale transform of the full configuration for six-polytopes with ten
facets. The signed planar construction there has a prescribed
corank. Here select the \(n\) incident normals \(N=(n_1,\ldots,n_n)\)
at the original vertex \(p\), and any two other walls. This selection
is available independently of the total number of facets. Use \(N\)
as a matrix of columns. Write
\[
 G=N^\top JN,\quad C=G^{-1},\quad l_i=\sqrt{C_{ii}},\quad
 U_i=NCe_i/l_i,\quad K_{ij}=C_{ij}/(l_i l_j),
\]
where \(J\) is the Lorentz form. Each exterior unit normal is
\(w=s p-NC\beta\), with \(s>0\) and \(\beta_i=-w\cdot n_i\ge0\).
For another such normal \(w_k\) the relation is
\[
 w/s-w_k/s_k+NC(\beta/s-\beta_k/s_k)=0 .
\]
These \(n+2\) normals have rank \(n+1\), so this generates the kernel.
There may be zero entries. No sufficiency test for faces is needed.

Use coordinates \(u_i=l_i\beta_i/s\), \(a=Ku\).
For any known exterior wall \(w_k\ne w\), write
\(A^k_i=(NC\beta_k)\cdot U_i\). The acuteness inequalities in these
coordinates, and the squared norm of \(w\), give
\[
             A^k\cdot u\le s_k,\qquad u^\top K u=1+1/s^2 .
\]
The first row is unchanged if \(A^k,s_k\) have both been multiplied
by the same positive scale. In particular a known wall closing several
edges has one vector, with all coordinates kept together.

## A small LP on the same wall

Take a nonnegative nonzero direction \(r\) in the \(U_i\) basis
and put \(B=r^\top K r\). Its first wall has slope \(r^\top a\).
First bound this slope separately for every possible closer of
**any** edge, using the complete pools of remaining choices. For
a wall missing all edges, the endpoint shadow bound from the
[edge calculation](coverage.md) gives \(a_i\le t_i\), with \(t_i\)
an upper bound on the actual edge tangent. Thus \(0\le u_i\le a_i\le
t_i\le1\) by inverse positivity. Every already assigned closer
supplies its acuteness row since it differs from this wall.

Search for a slope at least \(L>0\). Set
\(g=\max(1,L^2/B)\). By Cauchy–Schwarz, \(Q=u^\top K u\ge g\).
In addition to \(Ku\le t\) impose
\[
 \begin{split}
 t^\top u&\ge g,\\
 \sum_{j\ne i}\sqrt{1-K_{ij}^2}\,u_j&\ge
                  \sqrt{(g-t_i^2)_+},\\
 \sum_{j\ne i}(1-K_{ij}^2)t_j u_j&\ge (g-t_i^2)_+ .
 \end{split}
\]
For the second inequality project \(\sum_j u_j U_j\) perpendicular
to \(U_i\) and use the triangle inequality. For the third use
\(K_{ih}\ge K_{ij}K_{jh}\), from the nonnegative inverse after
deleting \(j\). Hence \(a_i\ge K_{ij}a_j\) and
\[
 Q-a_i^2=\sum_{j\ne i}u_j(a_j-K_{ij}a_i)
          \le\sum_{j\ne i}u_j(1-K_{ij}^2)t_j .
\]
The original Coxeter spectrum gives \(u_j=0\) or
\(u_j\ge l_j\sqrt{g-1}/2\). For a known wall in scale \(z_k>0\),
\(s_k-A^k\cdot u=-z_k(w\cdot w_k)/s\), where the scalar product on
the right uses both unit normals. This slack is zero or at least
\(z_k\sqrt{g-1}/2\). Either omit a disjunction or retain both
branches. If the positive threshold exceeds the upper bound on
the corresponding quantity, use zero. This includes all disjoint
distances and every finite label. Projection onto a face could
change the positive threshold. Use this calculation only on the
original unit normals.

## Retaining the whole face of the ray

Put \(I=\{i:r_i>0\}\), \(S=I^c\), \(D=G_{SS}^{-1}\), and
\(v=\sum u_i U_i\). The first cutter meets all old walls indexed by
\(S\) at the finite exit point. Thus \(\beta_S^\top D\beta_S<1\).
There is at most one positive \(\beta_j\) on each connected component
of \(S\). Otherwise the path between two positive contacts together
with the cutter has a cycle. The quadratic form on the all-ones
vector of that cycle is nonpositive since each bond has weight at
least \(1/2\). This contradicts positive definiteness at the exit.

If \(D_{jj}\ge4\), put \(u_j=0\). Otherwise set \(b_j\) equal to
\(1/\sqrt{D_{jj}}\) or use an upper bound for the finite cosines
that satisfy \(D_{jj}\cos^2(\pi/m)<1\). For any connected component
\(T\) of \(S\) and any positive scalar \(c\), we obtain
\[
       2c\sum_{j\in T,\ D_{jj}<4}\frac{u_j}{l_j b_j}
           \le 2c/s\le Q-1+c^2\le t^\top u-1+c^2 .
\]
When two coordinates \(i,j\) in \(T\) are positive in a trial LP
solution, one may split into \(u_i=0\) and \(u_{T-\{i\}}=0\).
Every actual first wall belongs to at least one branch.

Subtract the normal projection \(N_S D(\beta_S/s)\) from \(v\).
In the unit duals on \(I\) the resulting vector has coefficients
\[
      u'_i=u_i-l_i\sum_{j\in S}(G_{iS}D)_j\,u_j/l_j\ \ge 0 .
\]
Its scalar products with \(U_i\), \(i\in I\), are still \(a_i\).
Its squared norm is \(Q-\beta_S^\top D\beta_S/s^2>1\), and
Cauchy–Schwarz on the ray still gives the lower bound \(L^2/B\).
Consequently \(g\le\sum_{i\in I}t_i u'_i\). The restricted
inverse and every coefficient are evaluated on the actual retained
Gram. The projection here uses no Coxeter property of the face.

## Recovering a price

Maximize \(c^\top u\), \(c=Kr\), subject to these rows \(Du\le b\)
and the box \(0\le u\le t\). For every \(y\ge0\) an upper bound is
\[
               b^\top y+t^\top(c-D^\top y)_+ .
\]
A floating point pivot sequence only proposes \(y\). Use nonnegative
dyadic multipliers, round each left coefficient down, and round the
right side and objective up. Check the displayed bound with outward
rounding. No sign of a floating point residual decides exclusion.
Take the larger bound at every split. Since the rows tested a slope
at least \(L\), retain \(L\) itself, the price of all known and
possible closers, and any previously proved upper bound by taking
the minimum of independently valid bounds.

For a final slope bound \(M\), compactness requires \(M^2>B\).
Otherwise the ray would never leave before the ideal boundary.
The point at Klein parameter \(1/M\) is in every original halfspace.
For the original centre \(p-x\) the resulting row is
\[
          \sum_i r_i (x\cdot U_i)\ \ge\ M-\sqrt{M^2-B}.
\]
Only the same actual \(x\) enters this and all earlier comparisons.
Integrating on the current alternative gives a row of the original
local linear program. All inherited variables, incidence equalities,
component domains and 26 free potentials remain unchanged.

The [checker](gale_price.hpp) tests nonnegative directions suggested
by the common-ray calculation. On Bugaenko's compact eight-dimensional
chamber it checks all 41 vertex charts, including the actual exterior
walls that close no axis. For the additional retained-face rows the
test first verifies, against every other exterior wall, which wall
is first at the proposed dyadic direction. The
[numerical guide](../../../scripts/propose_compact_gale_rays.py)
can also look for directions at printed open boxes. Its rounded data
and solver statuses contribute no inequalities to a certificate.

## Following the same wall to the next vertex

This test is for the ambient chamber. Start at a vertex \(q\)
obtained by following an actual edge from \(p\). Let \(G\) now
denote the incident Gram at \(q\), \(C=G^{-1}\), \(l_i=\sqrt{C_{ii}}\),
\(U_i=\sum_j C_{ij}n_j/l_i\), \(f_j=F(n_j)\), and \(H=F(q)\).
In this paragraph \(U_i f\) means \(\sum_j C_{ij}f_j/l_i\).
Fix an axis \(i\) on which each known exterior wall has
\(A_i<s\), with \(A_i\) the axial spatial coefficient and \(s\)
the time at \(q\), in the same scale. The true closer \(w\) of
this edge is distinct from all these walls. Write \(S=i^c\),
\(D=(G_{SS})^{-1}\), padded by a zero row and column, and set
\[
 \beta_j=-w\cdot n_j\quad(j\ne i),\qquad
 \beta_i=0,\quad V=D\beta,\quad R^2=1-\beta^\top D\beta>0 .
\]
The last strict inequality holds by positive definiteness at the
next vertex \(r\). At most three \(\beta_j\) are positive, since
each costs at least \(1/4\). Two such entries in one component
of \(S\) would make a cycle. The complete spherical replacement
patterns of [steps.hpp](steps.hpp) suffice. A terminal cosine
interval includes the full unbounded tail. This use of the list
does not depend on a lower bound for the nonzero pivot.

With \(z=\operatorname{sech}d(q,r)\) and \(t=\sqrt{1-z^2}\), one has
\[
 zr=q-tU_i,\qquad zw=Rtq-RU_i-z\sum_j V_jn_j.
\]
The spatial coefficients follow by taking products on \(S\),
then using \(r\cdot w=0\) and \(w^2=1\) with positive time.
For a known exterior vector \(a\) of scale \(z_a\), write
\(b_j=-a\cdot n_j,\ A_i=(Cb)_i/l_i,\ s=-q\cdot a\).
The contact tests are
\[
 -zw\cdot n_i=R/l_i-z(C\beta)_i/C_{ii},\qquad
 -zw\cdot a=R(ts-A_i)-zV^\top b.
\]
Use the original label spectrum with scales \(z\) and \(zz_a\),
respectively. In particular each \(A_i/s\le t\).
Keep \(z\) in the whole resulting interval and cover a split by
two closed children. The value zero only enlarges the domain.

For an interval of \(z\), test the contact numerator against every
finite label and the closed tail ending at infinity. Suppose the
surviving contact values against \(a\) have lower bound \(\gamma\).
Put \(L=V^\top b+z_a\gamma\). All terms on the right of
\(Rs\sqrt{1-z^2}\ge RA_i+zL\) are nonnegative. Squaring gives
\[
 (R^2s^2+L^2)z^2+2RA_iLz\le R^2(s^2-A_i^2).
\]
Its positive root bounds \(z\) from above. A finite upper bound
on the contact gives the reverse inequality and a lower root.
The released normal uses the linear version
\(R/l_i=z(\gamma+(C\beta)_i/C_{ii})\) at its actual contact.
The implementation rounds these roots outwards. When the
intervening arithmetic is too wide it leaves the interval unchanged.

In the LP write \(P=H-tU_i f=zF(r)\) and
\(W=RtH-RU_i f-zV^\top f=zF(w)\). Use \(P\le z\),
\(W\ge0\) and the applicable wall cap on \(W\).
The inverse at \(r\) is \(D+(V+e_i)(V+e_i)^\top/R^2\).
The new incident heights in scale \(z\) are \(zf_j\) on \(S\)
and \(W\) at \(i\). The exterior wall \(a\) now has scaled
time \(s-tA_i\) and contacts \(zb_j\) on \(S\) with the new
contact above at \(i\). The released \(n_i\) has scaled time
\(t/l_i\), contacts \(-zG_{ij}\) and the first new contact.
Use these values in the [edge and distinct-opposite rows](endpoints.md)
at \(r\), with the whole comparison multiplied by \(z\). Only a
strict closure assigns the closer. The rows require neither \(q\)
nor \(r\) to be a maximum. If the pivot cannot be separated from
zero the inverse tests may be omitted.

Finally write \(q=(p+\sum m_j n_j)/T\), in the incident normals
at \(q\). Every expression \(cH+v^\top f\) is exactly
\(c/T+(v+cm/T)^\top f\). The \(f_j\) are nonnegative, so the
constant and coefficients can be rounded down in an upper comparison
before substitution of the original wall heights. All rows now
involve precisely the same vector at \(p\). The
[implementation](continuation_lp.hpp) charges an axis only when
every replacement and interval is excluded. A time limit, incomplete
list or unresolved branch leaves that test inconclusive.
The eight-dimensional regression hides each actual closer in turn
and evaluates the rows at the original vector in each of the
\(41\cdot8\) directed edges.

One further application is allowed on a surviving interval.
Indeed the same new wall in the original frame is
\[
 zw = c p+\sum_j(c m_j - R C_{ij}/l_i-zV_j)n_j,\qquad
 c=Rt/T .
\]
For a vector stored in a different scale, divide the corresponding
coefficient by that scale. This reconstructs its time, its spatial
coordinates and its scalar products with **all** previously known
normals. For the incident normals one can use the defining products
directly. The new vertex replaces just the released normal and the
unknown wall must pass all the tests there with the same \(F\).
An additional edge test is applied only if the new frame has
certified positive pivots. It uses the entire prior interval for
each length. The regression checks the transported time, every
spatial coordinate and every other contact against the original
wall data at all directed edges.

At a maximum on a [marked facet](marked_ridges.md) use \(F'\)
normalized there in place of \(F\). Follow only directions retaining
that facet, both from the original vertex and from \(q\). The test
then has \(P\le z\) as before and \(W\le zf_m\) since \(m\) is
the greatest wall. All new axial and distinct-opposite comparisons
retain \(m\) too. In the regression, whenever an unchanged wall
has height provably at least the new wall height, one can also test
this variant with that wall as \(m\).

The [union checker](../../../scripts/check_compact_marked_union.py)
can combine comparisons from several frozen versions. If a comparison
at \(b_0\le b\) excludes a type, it excludes that type at \(b\)
with the very same functional, marked facet and maximizing vertex.
For this transfer the checker requires the entire incident diagram,
the marked index and the dimension to agree. It recomputes the
remaining ridge prices at \(b\). Only a completed type is used from
an interrupted list of cases.
