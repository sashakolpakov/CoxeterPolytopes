# Counting contacts with the retained walls

Keep a closing wall \(c_i\) at edge \(i\), in the normalization
\(\ell_i c_i=t_i p-U_i-R_i\) of the
[edge model](compact_edge_squares.md). In the retained span,
let \(H_{ij}\) be dual to \(n_j\) after deleting \(n_i\).
Set \(b_{ij}=R_i\cdot n_j\) and \(D_{ij}=H_{ij}^2\).
Inverse positivity gives nonnegative coefficients in
\[
 R_i=\sum_{j\ne i} b_{ij} H_{ij}.
\]
These heights \(b_{ij}\) can be read from the existing
transverse coordinates. The old Gram restricted to the retained
normals has inverse with \(j\)-th diagonal \(D_{ij}\).
In particular \(D_{ij}\ge1\).

Let \(a_{ij}\) indicate \(b_{ij}>0\). If this happens then
\(b_{ij}\ge\ell_i/2\) by the original cosine spectrum. Two
positive contacts in the same connected component on deleting
\(i\) would give a cycle at the other endpoint. This contradicts
positive definiteness there. Thus the different nonzero terms in
the expansion of \(R_i\) are orthogonal. It follows that
\[
       |R_i|^2=\sum D_{ij} b_{ij}^2,\quad
       \ell_i^2-|R_i|^2=1-t_i^2=r_i^2.
\]
Consequently every active contact has
\(D_{ij}<4,\ b_{ij}\sqrt{4-D_{ij}}\ge r_i\).

## An additive estimate

Use \(b=b_{ij},D=D_{ij}\) on the right. Then
\[
         \ell_i-r_i\ge
             \sum_{D<4}\big(2-\sqrt{4-D}\big)b .
\]
Indeed the summand of \(\ell_i-r_i\) is
\(Db^2/(\ell_i+r_i)\). At a positive contact, use
\(\ell_i\le2b\) and \(r_i\le b\sqrt{4-D}\). These comparisons
also show when equality can hold. Either every contact vanishes
or there is just one positive contact and its label is three.

Put \(E_i=\ell_i-r_i-\sum_{D<4}(2-\sqrt{4-D}) b\).
In this definition of \(E_i\) we now restrict the sum to the
original component containing \(i\), leaving \(\ell_i-r_i\)
unchanged. Classify contacts among *all* the retained walls,
including those in other components.

1. All contacts with retained walls vanish. Then \(R_i=0,\ell_i=r_i\).
2. There is a single simple contact in the chosen component.
   If its position is \(j\), then
   \[
       \ell_i=2r_i/\sqrt{4-D_{ij}},\qquad
       R_i=(\ell_i/2)H_{ij},\qquad 2b_{ij}\ge r_i .
   \]
3. In every other case \(64E_i\ge r_i\).

For the third assertion put \(x_j=D_{ij}(b_{ij}/\ell_i)^2\)
and \(\psi(s)=1-\sqrt{1-s}\). We have
\(\ell_i-r_i=\ell_i\psi(\sum x_j)\). Each nonzero \(x_j\)
is at least \(1/4\). The individual linear estimate above
also bounds the term \(\ell_i\psi(x_j)\) from below.
Since \(\psi''\ge1/4\), two positive terms leave excess at least
\(\ell_i x_jx_k/4\ge\ell_i/64\). A single term in another component
contributes at least \(\ell_i\psi(1/4)\) with no subtraction.
Finally if \(b/\ell_i=\beta\ge1/\sqrt2\), then
\[
 \psi(D\beta^2)-(2-\sqrt{4-D})\beta
 =D\beta\left(\frac{\beta}{1+\sqrt{1-D\beta^2}}
                -\frac{1}{2+\sqrt{4-D}}\right)
 \ \ge\ D\beta(\beta-1/2)/2>1/64 .
\]
These cases use only the gap between labels three and four
and the positive definite replacement at the endpoint.

## Detecting the length of a single edge

Write \(w=\tanh(L/2), t(w)=2w/(1+w^2)\) and
\(r(w)=(1-w^2)/(1+w^2)\). Use the [original
moments](compact_edge_squares.md) of \(1,t,w,(1-r)/2,t^2\),
written \(m,T,W,Y,A\). Choose any rational \(0\le a<b\le1\)
with \(a+b>1-ab\). Put \(s=a+b,\ p=ab\) and
\[
 \lambda=\frac{2s(1-p)}{s^2-(1-p)^2},\qquad
 Q(w)=\frac{(w-a)^2(w-b)^2(1+\lambda w)}{(1+w^2)^2}.
\]
The coefficient of \(w^3\) in the numerator is the sum of the
coefficients of \(w,w^5\). Therefore its integral can be written
without introducing a new moment. If the coefficients are \(q_k\),
\[
 \int Q(w)=q_0(m-Y-A/4)+q_1T/2+q_2 A/4
                 +q_4(Y-A/4)+q_5(W-T/2).
\]
Indeed the integrals of \(w^j/(1+w^2)^2\) for \(j=0,2,4\)
are the three even expressions. The integrals of the odd
powers at indices \(1,3\) add up to \(T/2\), and those at
\(3,5\) add up to \(W-T/2\).

For \(\epsilon>0\) define
\[
 P(w)=2\frac{(t(w)-t(b))^2+16 Q(w)/\epsilon^2}
                   {(t(b)-t(a))^2}.
\]
It is nonnegative and \(P(w)\ge1\) if \(|w-b|\ge\epsilon\).
In fact \(|t'|\le2\) and \((1+w^2)^2\le4\) on \([0,1]\),
so the second term in the numerator is then at least
\((t(w)-t(a))^2\). The sum of the two squares is at least
half the squared distance between their anchors.

## Checking the two walls together

Take edges \(i,k\) in the same old component. Give each its
own two anchors. Test the two closed intervals about their upper
anchors, using a common \(\epsilon\) with \(b+\epsilon<1\) for
both. Denote their respective positive lower bounds for \(r\)
by \(h_i,h_k\). The two lists of choices in cases 1 and 2 are
finite. Include every possible retained position \(j\) with
\(D_{ij}<4\). Write \(v_i=U_i+R_i\). Check whether the following
two numbers can be allowed contacts, with one check of the
first kind on each edge,
\[
           \frac{v_i\cdot n_i}{\ell_i},\qquad
           \frac{t_i t_k-v_i\cdot v_k}{\ell_i\ell_k}.
\]
These formulas follow from the actual unit wall
\(c_i=(t_i p-v_i)/\ell_i\). For the first product use
\(U_i\cdot n_i=1/d_i\) and
\(H_{ij}\cdot n_i=-C_{ij}/C_{ii}\), with \(C=G^{-1}\).
The second product also allows a common wall, in which case
the answer is \(-1\). For both products keep all cosines
\(\cos(\pi/m)\) through \(m=16\) and the entire interval
\([\cos(\pi/17),\infty)\). Thus large finite labels and
unbounded disjoint distances are included. The
[calculation](compact_contact_spectrum.py) uses rational
outward intervals and skips any comparison requiring division
by a possibly vanishing length factor.

Choose sets \(J_i,J_k\) of simple contacts so that every surviving
pair of choices has at least one chosen contact. This can be
checked just by scanning the two lists. A surviving pair of
empty choices prevents using this test. Whenever the cover
exists, the following pointwise inequality holds,
\[
  1\ \le\
    \sum_{e\in\{i,k\}}\left(
       P_e(w_e)+\frac{64 E_e+2\sum_{j\in J_e}b_{ej}}{h_e}
                      \right).
\]
Outside a length interval use its polynomial. Inside both, an
exceptional contact pays by case 3. In the remaining choices,
a selected contact pays by case 2. This proof also treats a
wall closing both directions. The inequality needs only the
existing one-edge moments. Its justification uses both edges
of one chamber before averaging.

## Generating LP rows

The scope is the [common lift for all incident frames](compact_wall_flow.md#which-chambers-enter)
with [all inherited constraints](compact_opposite_products.md).
Use the total frame mass for the left side of the integrated
inequality. It equals the old component count in the actual lift
and allows the zero-deficit reference. Apply the additive bound at
every position of the components of types \(A,B,D,E\) in those
frames. Other types retain their inherited rows. No change to
the unbounded label domain is involved. For the linear contact
\(b_{ij}=\sum_{l\ne i}G_{jl}d_l B_{il}\) use lower coefficients
in the subtracted sum, upper coefficients for selected payments
and nonnegativity of \(B_{il}\). A lower bound \(D_{ij}\ge4\)
forces the lower linear estimate for \(b_{ij}\) to be nonpositive.

To select test points the [driver](../../scripts/run_compact_contact_spectrum.py)
uses a rational solution of the parent LP, without assuming it has
a representing measure. Given its first four values
\(y_0=m-Y,y_1=T/2,y_2=Y,y_3=W-T/2\), solve
\[
   y_2-s y_1+p y_0=y_3-s y_2+p y_1=0.
\]
This is the two-node quadrature formula for weights
\(1/(1+w^2)\). Approximate roots of \(w^2-sw+p\) suggest
the anchors. Keep a proposal only if the two rational values meet
the hypotheses of the polynomial test. The search tries interval
widths from \(2^{-6}\) down to \(2^{-16}\) by factors of four.
It builds a cover using the lower cost at each remaining pair
when a choice is available. All the resulting inequalities are
uniform in the lengths and labels. Keep a separating row only
after checking its rational evaluation on the parent point.

For the compact eight-dimensional control use both measured
\(E_8\) links. Check the retained contacts against the measured
wall and test the polynomials on each length. In this regression
only, the half tangent and transverse coordinates use rational
root approximations on the \(2^{-64}\) grid and the wall scale
has \(2^{-38}\) extra. A separate check compares the angle lists
at each actual pair that falls in cases 1 or 2. These are local
implementation tests. Independent review of the geometric input
remains necessary.
