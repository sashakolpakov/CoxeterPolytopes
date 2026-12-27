# How far the last edge goes when simultaneous replacement fails

Use the same compact chamber, vertex \(p\), unit edge directions
\(-U_i\), lengths \(t_i=\tanh L_i\) and Gram \(K\) as in the
[product test](compact_angular_product.md). Choose distinct arriving
walls \(h_i\) in a set \(C\) of directions, of cardinality \(k\).
A replacement on \(D\subseteq C\) keeps every old wall except those
in \(D\), and takes \(h_j,\ j\in D\).

Suppose every proper replacement exists but the full one fails.
In particular \(k\ge2\). Keep all the old walls outside \(C\),
giving a face \(F\) of dimension \(k\). For each \(i\in C\)
the replacement on \(C-i\) gives a vertex \(q_i\). At this
vertex release the old wall \(i\) and follow that edge to \(r_i\).
We claim that **every** one of these \(k\) vertices satisfies
\[
      \tanh^2 d(p,r_i)\ \ge\ \frac1B,\qquad
      B=\max_{b\ge0,\, b\ne0}
                  \frac{(\sum_{j\in C} b_j t_j)^2}{b^\top K_C b}.
                                                               \tag{1}
\]
Any of the upper bounds on \(B\) from the product test may be
used. In particular \(B>1\). To see the simplest instance,
take a polygon with at least five sides. Each of its two edges
at \(p\), followed by the next edge in the same direction around
the polygon, reaches a vertex satisfying (1).

## Orientation in Klein coordinates

Write a point of the face in homogeneous coordinates as \(p-y\)
with \(y=\sum_{j\in C}a_j U_j\). Thus \(a_j\ge0\) and the old
wall \(j\) is given by \(a_j=0\). Clear all old normals outside
\(C\) from each new normal by orthogonal projection. It adds a
nonnegative combination of those old normals. Divide by the
positive negative product with \(p\), obtaining \(p-w_j\).
Here \(w_j\in\operatorname{span}\{U_i:i\in C\}\).
The corresponding wall inequalities are \(Aa\le{\bf1}\) for
\[
              A_{jl}=w_j\cdot U_l\ge0,\qquad A_{jj}=1/t_j.
\]
Indeed the \(U_l\) are nonnegative combinations of old normals,
and clearing the other normals has no effect on these products.

Every principal minor of \(A\) is positive. To prove this,
start with the empty minor and suppose the proper principal
minors on a nonempty set \(D\) are positive. In
\(u=\operatorname{adj}(A_D){\bf1}\) the coordinate \(u_i\)
is
\[
 \det A_{D-i}\,
  (1-A_{i,D-i}A_{D-i}^{-1}{\bf1})>0 .
\]
The parenthesis is the strict slack of \(h_i\) at the proper
replacement on \(D-i\). This uses simplicity and the fact
that the arriving walls are distinct. At the empty replacement
use slack one. Since \(A_D u=(\det A_D){\bf1}\), positivity
of the diagonal and nonnegativity elsewhere give the induction.

Along \(q_i r_i\) the coordinate \(a_i\) increases from zero and
all the other new walls stay tight. Hence \(w_i\cdot y\) increases
strictly, with slope \(\det A/\det A_{C-i}\) in \(a_i\).
This sign matters because distance to \(p\) can initially
decrease along the edge.

## A point on the last edge

In the Lorentz space of \(F\) project \(p-w_i\) off the other
\(p-w_j,\ j\ne i\). They have positive definite Gram by the
proper replacement at \(q_i\). The resulting vector adds a
nonnegative combination of those normals. Its square is strictly
negative. A positive square would make the full replacement
spherical by the Schur complement, and a zero square would give
a feasible ideal point. Indeed all products with the normals
used for projection are zero, the product with the source equals
the resulting square, and every other original wall has
nonpositive product by acuteness and nonnegativity of the
coefficients. These checks include all the old walls that
were cleared. The time coefficient is positive.

Thus, after scaling, the result is \(p-Y_i\) on the actual
edge \(q_i r_i\), with
\[
             Y_i=\sum_j \lambda_j w_j,\qquad
    \sum_j\lambda_j=1,\quad \lambda_j\ge0,\quad\lambda_i>0 .
\]
In the direction \(v\) of increasing \(a_i\) along the Klein
line we have \(w_j\cdot v=0\) for \(j\ne i\) and \(w_i\cdot v>0\).
It follows that \(Y_i\cdot v>0\), so the norm is nondecreasing
from \(Y_i\) to the end \(r_i\).

Now let \(a^*=A^{-1}{\bf1}\) and
\(d^*=\sum_j a_j^* U_j\). This is the simultaneous intersection
on the Klein affine chart, possibly outside the ball. All
coefficients are strictly positive by the minor argument.
We have \(w_j\cdot d^*=1\) for every \(j\). The residual
inequality in the product test gives
\(1=w_j\cdot d^*\ge U_j\cdot d^*/t_j\). Hence
\[
  1=Y_i\cdot d^*\le\|Y_i\|\,\|d^*\|,\qquad
  \|d^*\|^2\le\sum_j a_j^*t_j\le\|d^*\|\sqrt B .
\]
The squared norm of the Klein displacement from \(p\) is the
squared hyperbolic tangent of distance. Thus (1) holds with
the stronger denominator \(\|d^*\|^2>1\), which retains the
projected contacts. No wall outside the selected set has been
discarded in testing the auxiliary point.

## A linear inequality on heights

Fix an interior centre \(z\), set \(H_p=-z\cdot p\), and write
\(Z_F\) for the height of its orthogonal projection on the face.
Set \(E_p=H_p^2-Z_F^2\). The projection has tangent part of
squared norm \(E_p\) at \(p\). For every \(0<u<1\),
\[
 \boxed{\quad
 E_p\ \ge\ \frac{1-u}{1+u}H_p^2+
   \frac{(1-u)^2}{u}\left(\frac{H_p^2}{1-u^2}-BH_p^2\right)
             +\frac{u}{1+u}(H_p^2-H_{r_i}^2) .\quad}              \tag{2}
\]

Indeed put \(s=\tanh^2 d(p,r_i)\). Evaluating the height at
\(r_i\), Cauchy gives
\[
 H_p\le\sqrt{s E_p}+\sqrt{1-s}\,H_{r_i}.
\]
Multiply by \(2H_p\) and apply Young's inequality with
\(a=1/(1+u),\, b=1/u\), giving
\[
 2H_p^2\le E_p/a+H_{r_i}^2/b+(b-(b-a)s)H_p^2.
\]
Here \(b>a\). Insert \(s\ge 1/B\ge 2(1-u^2)-(1-u^2)^2B\)
and rearrange. This proves (2).

At a vertex farthest on \(F\) the last term is nonnegative.
Taking the supremum over \(u\) proves
\[
     \frac{E_p}{H_p^2}\ \ge\
       \frac{1-\sqrt{1-1/B}}{1+\sqrt{1-1/B}} .
\]
This conclusion also follows by using the actual point on
the last edge directly. More generally if a face is not
the product in the [product test](compact_angular_product.md),
some partial selection is a minimal failure. At a farthest
vertex on that face, one may apply this inequality with the
energy of the whole face and any common upper bound on the
prices of the partial selections. This uses monotonicity of
the right hand side and containment of the smaller tangent
space. In particular one may always use the sum of maximum
squared speeds over the groups of arriving walls.

## All long polygons with no new variables

Let \(k=2\). At every corner of every polygon with at least
five sides the two arriving walls are different and do not
meet in the polygon. Thus the hypothesis holds. In either
cyclic orientation \(p\mapsto r_i\) is translation by two
steps, a bijection on corners. The last term of (2) sums
to zero for each fixed \(u\).

Put \(K=K_{ij}\), \(w=t_i^2+t_j^2\). By the
[plane inequality](compact_angular_speed.md),
\(P=t_i t_j\ge K\) and \(w\ge1+K^2\). The forest bound gives
\[
 B\le\frac{w-2KP}{1-K^2}\le
         \frac{w+2K}{(1+K)^2}
    \le \frac{w+2l}{(1+l)^2},\qquad 0\le l\le K.
\]
In fact \(w\le1+P^2\) implies
\(w-1-K^2\le(P-K)(1+K)\), giving the middle inequality.
The last expression decreases in \(l\) since \(w\ge1\).

Sum (2) at fixed retained component count over these polygons.
At each corner use the existing observations \(z,b,c\) of the
[polygon size partition](compact_angular_sizes.md), so that
\(H_p^2=z+b+c,\ E_p=b+c\); the code also has \(w H_p^2\).
The lower bound \(l\) may vary with the corner, with \(u\)
constant in the sum. This gives rational LP rows for the full
range of labels. A second choice sums (2) without keeping
\(u\) fixed across corners, provided the total coefficient
\(u/(1+u)\) at each corner and its two-step translates agrees.

## Exact check

The [check](../../scripts/check_compact_angular_poles.py) uses
the stored compact example of dimension eight. It reconstructs
the missing replacements, tests every original wall at the
projected points, checks their order on the edges and compares
the distances in the quadratic field. It tests (2) on both
orientations and the LP rows on the long polygons. The lemma
uses no restriction on the number of sides or on the labels.
The new geometric argument remains subject to independent review.

## Charging higher dimensional faces

Write \(m_p=H_p^2,\ \rho=u/(1+u),\
\alpha=(1-u)/u,\ \beta=(1-u)^2/u\).
On a minimal failure of dimension \(d\), equation (2) says
\[
       (\alpha-\beta B)m_p
          \le(1-\rho)E_p+\rho E_{r_i}.
                                                               \tag{3}
\]
Within this \(d\)-face the assignment \((p,i)\mapsto(q_i,r_i)\)
is injective. Indeed the oriented edge specifies the facet
through \(q_i\) omitted on that edge. It is the facet retaining
the old wall \(i\). It is a cube of dimension \(d-1\), since
all replacements with the remaining directions exist. Thus
\(p\) is the unique antipode of \(q_i\) in the cube. This
proves injectivity without a global orientation. A target receives
at most \(d\) charges and (3) can be averaged over all \(d\)
choices of \(i\).

For example in dimension three consider the corners of a
noncubical three-face where all three incident polygons are
quadrilaterals. Exactly these corners are minimal failures in
dimension three. Indeed all pairs of replacements are possible
and all arriving walls are different, but a triple replacement
would make a cube. For each other noncubical corner choose
a polygon which is a triangle or has at least five sides.

More generally let \(W\) be a price on \(k\) directions bounding
\(B\) for every partial selection of distinct arriving walls
and satisfying \(Wm_p\ge E_{p,F}\) on their \(k\)-face.
The sum of squared speeds, with any of the forest deductions
in the product test, is one such choice. On any corner,
\[
  (\alpha-\beta W)m_p\le(1-\rho)E_{p,F}+\alpha Z_F^2
\]
since \(\alpha-\beta=1-u\le1-\rho\). For \(k=3\), summing this
on corners other than the triple failures, and (3) at those
failures, gives
\[
 \sum_{p,F}((\alpha-\beta W)m_p-E_{p,F})
 \le \alpha\left(\tfrac43\sum_{p,F}N(p,F)Z_F^2+
            (n-2)\sum_{p,Q:\ |Q|\ne4}Z_Q^2\right).
\]
The cubes are paid by the visible bonds at price \(3/4\).
The other exceptions use \(Z_F^2\le Z_Q^2\) for a chosen
polygon \(Q\subset F\) with \(|Q|\ne4\) sides. Each polygon
is in exactly \(n-2\) three-faces.

There is a second row at every \(k\ge2\). In each nonproduct
corner choose one minimal failing selection of size \(d\).
Necessarily \(d\le5\). A minimal nonspherical subset of the
replacement walls must include every entering wall, since after
removing even one of these walls one has a subset of a proper
replacement. Such a minimal diagram has at most five nodes
by the Lannér bound. Apply (3) in its actual \(d\)-face
\(D\), increasing \(B\) to \(W\) and \(E_{p,D}\) to \(E_{p,F}\).
Sum, using injectivity for the last term at each fixed \(D\)
and \(F\). Write \(L_k\) for the minimum product price from
the bond count over positive parts of sum \(k\). We obtain
\[
 \begin{split}
 \sum_{p,F}((\alpha-\beta W)m_p-(1-\rho)E_{p,F})
 &\le \frac{\alpha}{L_k}\sum_{p,F} N(p,F) Z_F^2\\
 &\qquad+\rho\sum_{d=2}^{\min(k,5)}
        \binom{n-d}{k-d}\sum_{p,D:\ \dim D=d} E_{p,D}.
 \end{split}
\]
Here product corners are paid by the first term. The binomial
coefficient counts containing faces by simplicity. All the
measurements refer to the same original centre.
