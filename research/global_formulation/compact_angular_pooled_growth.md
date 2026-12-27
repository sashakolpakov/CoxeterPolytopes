# Growth of the face numbers without a facet cutoff

**Proposed rows, pending independent review.** Let \(X\) be any
\(d\)-face of a compact hyperbolic Coxeter chamber, including the
chamber itself, and let \(d\ge4\). Write \(g_j=g_j(X)\) for the
[first differences](compact_angular_links.md#the-same-count-in-each-face)
of its \(h\)-vector. We prove
\[
           j g_{j+1}\ \le\ (D_d+j)g_j,
             \qquad 1\le j<\lfloor d/2\rfloor .                 \tag{1}
\]
Here \(D_d\) is an explicit integer depending only on dimension.
The point of (1) is the [pooled class](compact_angular_surplus.md)
of \(2d\) or more facets. There is no bound on the number of
facets in this class. At fixed facet count the existing growth
inequality can be stronger.

## A bounded number of later neighbours

Work in the Lorentz space of \(X\), with unit outward facet
normals \(n_i\). Distinct normals have nonpositive inner products.
Indeed if \(R\) retains \(X\), orthogonal projection off the span
of \(R\) subtracts \(G_{iR}G_R^{-1}G_{Rj}\ge0\) from the original
Gram entry. The inverse is entrywise nonnegative since \(R\) is
spherical. Normalizing each projected normal preserves the sign.
If two facets meet their two normals have positive definite Gram
by the same projection. This uses [the original walls](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
and does not require a Coxeter structure on \(X\).

Choose a unit timelike interior point \(o\) of \(X\). Order its
facets by decreasing \(f_i=-o\cdot n_i>0\), breaking ties
arbitrarily. For fixed \(i\) take only **later** facets \(j\)
meeting \(i\). Set
\[
  c_j=-n_i\cdot n_j\in[0,1),\quad s_j=\sqrt{1-c_j^2},\quad
  o_i=\frac{o+f_i n_i}{\sqrt{1+f_i^2}},\quad
  N_j=\frac{n_j+c_j n_i}{s_j}.
\]
In \(n_i^\perp\) the first vector is unit timelike and \(N_j\)
is unit spacelike. Write
\[
 a_j=-o_i\cdot N_j
     =\frac{f_j+c_j f_i}{s_j\sqrt{1+f_i^2}}
      \le\frac{1+c_j}{s_j},\qquad
 u_j=\frac{N_j-a_j o_i}{\sqrt{1+a_j^2}} .
\]
The \(u_j\) are Euclidean unit vectors in dimension \(q=d-1\).
For any two such facets, even if they are disjoint,
\[
 u_j\cdot u_k
 \le\frac{a_j a_k-c_jc_k/(s_js_k)}
          {\sqrt{1+a_j^2}\sqrt{1+a_k^2}}
 \le\frac{1+c_j+c_k}{2\sqrt{(1+c_j)(1+c_k)}}<\frac34 .        \tag{2}
\]
For the first step use \(N_j\cdot N_k\le-c_jc_k/(s_js_k)\).
The middle expression increases in each \(a\), since the derivative
in \(a_j\) has the sign of \(a_k+a_j c_jc_k/(s_js_k)\).
Substitute the two upper bounds. The resulting expression increases
in each \(c\), since the derivative in \(c_j\) has the sign of
\(1+c_j-c_k\). Its limit at \(c_j=c_k=1\) is \(3/4\).

Thus the number of later neighbours is bounded. For example the
balls of radius \(1/(2\sqrt2)\) about the \(u_j\) have disjoint
interiors and lie in the ball of radius \(1+1/(2\sqrt2)\).
Their volume ratio is \((1+2\sqrt2)^q<4^q\), so \(D_d=4^q-1\)
suffices.

### Smaller integer constants

A spherical cap of angular radius \(\pi/6\) contains at most \(q\)
of the directions. Indeed, subtract their projections on the cap
axis. By (2) the remaining vectors in dimension \(q-1\) have strictly
negative pairwise products. A zero vector would be alone. Otherwise
an affine dependence of these vectors, split into positive and
negative parts, would express the same vector in two ways with
negative mutual product. Thus they are affinely independent.

Average the cap over its axis. Its area fraction is
\[
 \frac{\int_0^{\pi/6}\sin^{q-2}t\,dt}{I_{q-2}}
  > \frac{2^{1-q}}{(q-1) I_{q-2}},\qquad
 I_k=\int_0^\pi\sin^k t\,dt ,
\]
by inserting the factor \(\cos t\) in the numerator. The neighbour
count is strictly below \(q(q-1)2^{q-1}I_{q-2}\). Using
\(I_0=\pi,\ I_1=2,\ I_k=(k-1)I_{k-2}/k\) and \(\pi<22/7\)
gives the following admissible integers.

| \(d\) | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| \(D_d\) | 47 | 150 | 426 | 1131 | 2867 | 7039 | 16852 |

### A rational polynomial certificate for the same packing

The [generator](compact_angular_pooled_growth.py) takes the smaller
of this cap estimate and the following polynomial bound at \(s=3/4\).
It suffices that all distinct directions have dot product at most
\(s\). In the following argument \(h_r^*\) is a dimension of a
polynomial space, unrelated to the face numbers.

On the unit sphere in \(\mathbb R^q\) with normalized area measure,
orthogonalize the restrictions of polynomials of degree at most \(r\)
against all lower degrees. The dimension left is
\[
 h_r^*=\binom{q+r-1}{r}-\binom{q+r-3}{r-2}.
\]
The subtracted term is zero for \(r<2\). Indeed the kernel of
restriction consists of multiples of \(\|x\|^2-1\). Division in the
last variable leaves an affine remainder which vanishes on both
hemispheres above the open unit ball.

Use the vector of values of an orthonormal basis at each direction.
Its squared length is constant by rotation invariance and equals
\(h_r^*\) by integration. The normalized inner product of two such
vectors is a polynomial \(P_r\) of their dot product. To see this,
fix one direction and average over rotations fixing it. Odd powers
of transverse coordinates integrate to zero and even total powers
contribute multiples of powers of one minus the squared dot product.
Thus \(P_r(1)=1\) and \(\int P_r^2=1/h_r^*\) with the induced
one-coordinate measure. The polynomials are mutually orthogonal,
so have exact degree \(r\) and parity \(r\). Orthogonality and parity
leave only two terms in
\[
 tP_r(t)=a_rP_{r+1}(t)+b_rP_{r-1}(t),\qquad
 a_r=\frac{q+r-2}{q+2r-2},\quad b_r=1-a_r.
\]
Indeed \(a_0=1\), evaluation at one gives \(a_r+b_r=1\), and
symmetry of multiplication gives \(b_r=h_{r-1}^*a_{r-1}/h_r^*\).

For an integer \(k\) put \(K=\sum_{r=0}^k h_r^*P_r\). The routine
\(\mathtt{harmonic}\) checks over the rationals that
\[
 c=-P_{k+1}(s)/K(s)>0,\qquad
 (t-s)Q=P_{k+1}+cK,\qquad Q=\sum_{r=0}^k u_rP_r,
 \quad u_r\ge0,\quad Q(1)>0 .
\]
It obtains the \(u_r\) by descending substitution in the recurrence
and checks the constant coefficient separately. Any such certificate
gives \(N\le\lfloor K(1)+1/c\rfloor\) for the number of directions.
In fact summing \((t-s)Q^2\) over ordered pairs gives at most
\(N(1-s)Q(1)^2\). Each matrix of \(P_r\) values is a Gram matrix
of rank at most \(h_r^*\) with trace \(N\). The sum of products with
any other such matrix is nonnegative. For two copies of the same
matrix the sum is at least \(N^2/h_r^*\) by Cauchy–Schwarz.
Expanding \((P_{k+1}+cK)Q\) therefore gives at least
\(cQ(1)N^2\). This proves the asserted upper bound. The finite loop
only searches for an explicit polynomial and must produce a checked
certificate in every dimension used.

## From meeting sets to first differences

There is an elementary count on the ordinary flags. Write
\(F_j=f_{d-j}(X)\) for the number of meeting \(j\)-sets of facets.
For \(1\le j<d\),
\[
                j F_{j+1}\le (D_d-j+1)F_j .                  \tag{3}
\]
Delete any member other than the first from a meeting
\((j+1)\)-set. The first member of the remainder has at most
\(D_d\) later neighbours and \(j-1\) of them are already present.
This proves (3) and in particular gives a uniform upper bound on
vertices per facet. It alone does not give (1), since the
coefficients of a first difference need not be positive in these
counts.

For (1) take the simplicial boundary of the ordinary polar of \(X\)
in a Klein chart with an interior origin. Form the real polynomial
ring with one variable per facet of \(X\) and kill all monomials
whose support is not a meeting set. By
[Stanley's theorem as stated in C. W. Lee, Theorem 3, p. 391](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/LeeCarl/CLee8.pdf#page=3),
one can further quotient by \(d+1\) linear forms so that the
dimension in degree \(j\) equals \(g_j\) for
\(0\le j\le\lfloor d/2\rfloor\). In detail, the first \(d\)
forms give dimensions \(h_j\), and multiplication by the last
form is injective from degree \(j-1\) to degree \(j\) in this
range. We need this statement for the face ring of this particular
polar, beyond the numerical Macaulay bounds on the sequence.

In each degree take monomials in lexicographic order, keeping a
monomial when its class lies outside the span of the preceding ones. The
kept monomials form a basis and their supports are meeting sets.
They are closed under taking divisors. Indeed a dependence of a
discarded monomial on earlier terms gives the same dependence
after multiplication by any fixed monomial, since the order
is preserved. This argument needs no choice of a basis by the LP.

Write each kept degree-\((j+1)\) monomial as a sorted list of
facet indices, with repetitions allowed, using the geometric
order of (2). Fix its first occurrence and delete one of the
other \(j\) occurrences, counting multiplicities. Every result
is kept in degree \(j\). Conversely, for a fixed result, the
deleted index must be its first index or one of at most \(D_d\)
later neighbours. If this index occurs \(k\) times in the tail
of the result, there are \(k+1\) deletions giving that result
from the reconstructed list. The sum of \(k\) over all indices
is \(j-1\), so the total is at most \(D_d+j\). This proves (1).
The same count in the quotient by just the first \(d\) forms
gives \(j h_{j+1}\le(D_d+j)h_j\) for \(1\le j<d\).

There is another count using smaller faces. In a kept monomial of
degree \(j+1\) with repetitions, delete a repeated copy by a fixed
rule. A degree-\(j\) result has at most \(j\) preimages of this kind.
For a squarefree monomial, start in \(X\) and take the first facet
of its support in the height order. Pass to that facet and repeat
with the remaining labels until two labels remain. Use one fixed
center and order on each face, independent of the monomial. Simplicity
identifies the surviving labels with distinct facets at each step.
The last face has dimension \(d-j+1\). Delete the later of its two
facets. Given the result the first \(j-1\) choices are unchanged
because each was made in the presence of the deleted label. Hence
the deleted facet is one of at most \(D_{d-j+1}\) later neighbors of
the remaining one. Every result is a kept divisor, proving
\[
 g_{j+1}\le \min\{(D_d+j)/j,\ D_{d-j+1}+j\}\,g_j .
\]
The generator uses this smaller coefficient in lowest terms.

## LP rows and a saved obstruction

For each supporting \(m\)-face and each \(4\le d\le m\) sum
over its \(d\)-faces with at least \(2d\) facets, and multiply
by its [common walk weight](compact_angular_weighted.md) before
summing over the supports. This includes the ordinary counts at
\(m=n\). In the notation of the [existing generator](compact_angular_surplus.py)
let \(G_j\) denote \(\mathtt{link\_g\_}d\mathtt{\_}d\mathtt{\_}j\)
with prefix \(\mathtt{walks\_}m\mathtt{\_}\) when \(m<n\).
In particular the resulting rows imply
\[
                  (D_d+j)G_j-jG_{j+1}\ge0
         \qquad(1\le j<\lfloor d/2\rfloor).
\]
In particular \(G_1\) is the actual sum of the first differences
in the pooled class. No new column, maximum label, facet cutoff or
change of any of the 26 free feature coefficients is needed. For
(3) use the same weighted sums of \(F_j\), computed from \(h\)
and thus from the \(G_j\) by the existing binomial transform.

In the [saved count assignment](../../results/compact_distance_20261223/n9/tube1lp/edgecount1/points.json)
the sparse entry named \(\mathtt{ray}\) has zero \(G_3\) in the
whole dimension-nine pool but
\[
              G_4=\frac{142178126006011733876353}
                           {296577848307282883535250}>0 .
\]
The row \(7042 G_3-3G_4\ge0\) therefore excludes that assignment.
This is a comparison to a previously saved restricted count
assignment. It does not establish a solver result for an extended
model or exclude all assignments of zero chamber mass.

## What a common PSD constraint can enforce

With the same nonnegative weights \(w\) per occurrence in a pool,
one could introduce \(T=\sum w\,g_1(X)^2\) and impose
\[
             \begin{pmatrix}G_0&G_1\\G_1&T\end{pmatrix}
              =\sum w\binom{1}{g_1(X)}
                           \begin{pmatrix}1&g_1(X)\end{pmatrix}
              \succeq0
\]
in the actual lift. The equality to the sum explains the lift.
The constraint on the three columns is positive semidefiniteness.
It forces \(G_1=0\) when \(G_0=0\), and (1) then forces every
higher \(G_j=0\). Thus the vertex sum in the pool also vanishes.
For fixed surplus the same implication follows from the existing
bounded counts. At the whole chamber this would enforce the
[zero-count implication](compact_angular_counts.md) in exact
feasible points.

There is a limitation. With unrestricted \(T\), every \(G_0>0\)
allows any \(G_1\) in this block alone by taking
\(T\ge G_1^2/G_0\). The projected cone need not be closed.
In particular this block alone cannot supply a strictly separating
linear certificate against a limit with positive \(G_1\) and
\(G_0\) tending to zero. The growth rows (1) hold at such limits
as well. In any numerical test the extra moment would require its
own justification for bounds or scaling.

## A bounded alternative using the projected heights

The [disjoint spherical caps](compact_angular_near_walls.md#larger-side-counts)
give a bounded lift. Fix \(d=8,9,10\) and use the actual squared
heights \(W_X\) of the angular model. For a side \(Y\) of \(X\)
put \(u_Y=W_Y/W_X=1+a_Y^2\), in the notation of that calculation.
The leading term of the cap integral gives, for \(b=(d-1)/2\),
\[
      \sum_{Y\text{ facet of }X} u_Y^{-b}
           \le (d-1)2^b I_{d-2}\le C_d .
\]
Here \(I_k\) has the indexing in this note. The constants
\(C_8=78,C_9=118,C_{10}=176\) suffice, using
\(\pi<22/7,\sqrt2<99/70\). This bounds a sum of inverse
powers with no bound on the number of sides.

Take any collection of \(d\)-faces with weights \(0\le w_X\le W_X\).
Define
\[
 A=\sum_X w_X,\qquad B=\sum_X w_X f_{d-1}(X),\qquad
 T_0=\sum_X w_X\sum_{Y\text{ facet of }X}u_Y .
\]
Jensen's inequality for \(t^{-b}\), on all the flags with weights
\(w_X\), gives \(B(T_0/B)^{-b}\le C_d A\) when \(B>0\).
Hence for any \(T\ge T_0\),
\[
                         B^{d+1}\le (C_d A)^2 T^{d-1}.           \tag{4}
\]
For \(B=0\) this holds directly.

Use [the existing linear counts](compact_angular_near_walls.md#linear-forms-and-checks)
\(D_{d,g}=\sum_{\dim X=d}W_X f_g(X)\), distinguished from the
single-index packing constant \(D_d\) in (1). On the full collection
with \(w_X=W_X\) take
\[
 A=D_{d,d},\qquad B=D_{d,d-1},\qquad T=(n-d+1)D_{d-1,d-1}.
\]
The multiplicity is the number of \(d\)-faces containing one
\((d-1)\)-face. At \(d=n\) the first two quantities are \(S_0,S_1\)
from the [ordinary counts](compact_angular_counts.md), and \(T\)
is the sum of the projected squared heights of the facets. In
particular \(T\le M=\sum_p H_p^2\) in the same scale. Every facet
has at least \(n\) vertices, \(W_Y\le H_p^2\) on it and every
vertex belongs to \(n\) facets. More generally
\(D_{d-1,d-1}\le\binom n{d-1}M/d\) by the same argument.

For one pooled class and one supporting dimension take \(A=G_0\)
and \(B=(d+1)G_0+G_1\). All walk weights assigned to a given \(X\)
sum to at most \(W_X\). One valid bound is
\[
            T=B+(n-d+1)D_{d-1,d-1}-D_{d,d-1}.
\]
This reserves all available excess \(\sum_{X,Y}W_X(u_Y-1)\) for
the selected class. Alternatively give each class and support its
own nonnegative excess \(T-B\), sharing the displayed total excess
over disjoint parts of the walk sum. The actual lift assigns
\(\sum_X w_X\sum_{Y\text{ facet of }X}(u_Y-1)\) to each part.

To express (4) exactly use a binary tree of two-by-two PSD blocks,
as in the [retained polar calculation](compact_angular_retained_polar.md#lp-rows-cone-form-and-the-zero-unit-boundary).
The sixteen leaves are two copies of \(C_d A\), \(d-1\) copies of
\(T\), and \(15-d\) copies of \(B\). Combine two nonnegative
entries \(x,y\) into \(z\ge0\) by \(z^2\le xy\), requiring the
root to be at least \(B\). Taking exact geometric means proves
sufficiency, including when \(B=0\).

For a smaller test put \(s=\lceil b\rceil\). Since \(T\ge B\),
(4) implies \(B^{s+1}\le C_d A T^s\), with the same strength
at \(d=9\). Put \(L=B\) for \(s=4\), \(L=T\) for \(s=5\).
Use nonnegative \(p,q\) with
\[
 \begin{pmatrix}C_d A&p\\p&L\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}p&q\\q&B\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}q&B\\B&T\end{pmatrix}\succeq0 .
\]
Their determinants give \(B^8\le C_d A L B^2T^4\), equivalent to
the rounded-exponent test for \(B>0\). Conversely take
\(p=\sqrt{C_d A L}\), \(q=\sqrt{pB}\). At \(B=0\) take both zero.
All auxiliary variables stay bounded at bounded \(M\).

The rational tangents to (4) are
\[
        2C_d A-(d+1)\rho^{d-1}B+(d-1)\rho^{d+1}T\ge0
                        \qquad(\rho>0).                        \tag{5}
\]
For \(T>0\) take the tangent to \((B/T)^{b+1}\) at
\(B/T=\rho^2\). At \(T=0\), (4) gives \(B=0\). All positive
rational prices together recover (4), but a finite selection
need not.

### Rows used in the test

The generator takes (5) at \(\rho=1,7/8,3/4,1/2,1/4\) both
on the full collection and on the union of the pooled classes
over all supporting dimensions. In the latter case \(G_i\)
denotes the sum over those dimensions. Each pooled face then has
weight exactly \(W_X\) by the walk identity, so the same bound
on \(T\) using all available excess applies once.

For the chamber itself the [leaf deletion rule](compact_angular_graded_growth.md)
can lower the growth coefficients further. Its check forms each
connected Gram of ranks three through five by replacing the two
negative entries at a bond of cosine \(w\) by \(-w^2,-1\).
Indeed on a tree one can recursively set the ratio of the two
diagonal scaling factors to \(w\). Diagonal similarity preserves
the inverse diagonal and the product of opposite inverse entries.
These give \(d_i^2\), the squared dual correlations and the
squares of all subtractions in the dot comparison. The check
identifies the surviving diagrams by every label-preserving
bijection and tests the comparison by squaring nonnegative
quantities in \(\mathbb Q(\sqrt5)\). The generator also verifies
each listed polynomial certificate and uses the smallest bound
it verifies, including the unrestricted face comparisons.

The separate [perpendicular edge comparisons](compact_angular_perpendicular_pairs.md)
use the same chamber, supports and coefficients. Together the
two generators only add scalar inequalities on existing columns.
Their controls recheck the stored examples. They leave the
registered models untouched.

## Comparison with the chamber polar inequality

At \(d=n\) write \(U=A\) for the chamber unit and \(V\) for
the ordinary vertex mass. The
[unmarked chamber polar bound](compact_angular_retained_polar.md#lp-rows-cone-form-and-the-zero-unit-boundary)
is
\[
                     V^{n+1}\le(2^n U)^2 M^{n-1}.
\]
It already forces all ordinary counts to vanish when \(U\) tends
to zero at bounded \(M\), since each is bounded by a multiple of
\(V\) by incidence. The full facet cone (4) gives the same
conclusion via \(B\to0\) and the elementary growth count (3).
Thus the zero-unit implication itself is already available from
the old cone. Finite tangent sets need not enforce it, and an
ordinary-count test rescaled to unit vertex count need not retain
the bounded height budget.

Away from zero, (4) charges **facet heights**. For positive
entries, its lower bound on
\(U\) divided by the unmarked polar lower bound is exactly
\[
        \frac{2^n}{C_n}
        \left(\frac{B}{V}\right)^{(n+1)/2}
        \left(\frac{M}{T}\right)^{(n-1)/2}.
\]
The facet price is strictly stronger whenever this ratio exceeds
one. No uniform dominance over the marked polar comparisons is
claimed. The class-specific version can also price a single
surplus class in a proper support, and (1) constrains successive
differences even if a height budget is unavailable. These are
separate possible uses. None excludes simultaneous decay of the
ordinary vertex and chamber masses.
