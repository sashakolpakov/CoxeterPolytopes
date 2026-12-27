# Upper bounds from one closing wall

The [contact calculation](compact_contact_spectrum.md) gives a
lower estimate on the scale of each wall. Here the same equation
gives upper bounds. They use the moment of the *same* opening and
the same edge length. No disjoint distance is truncated.

In a component of rank at least two write \(i\) for the released
axis, \(d_i=\sqrt{C_{ii}}\), \(a_j=C_{ij}/C_{ii}\) and
\(D_j=C_{jj}-a_j C_{ij}\). Use this notation on the fixed
components \(A,B,D,E\), with \(C\) the inverse incident Gram on
the component. The other components keep all their original rows.
For a unit closing wall \(c\), let \(\beta_j=-c\cdot n_j\).
The scale, lengths and transverse coefficients of the [edge
lift](compact_edge_squares.md) give
\[
   \frac1{d_i}=\ell\left(\beta_i+\sum_{j\ne i}a_j\beta_j\right),
   \qquad r^2=\ell^2(1-q),\qquad
   q\ge\sum_{j\ne i}D_j\beta_j^2,\qquad b_j=\ell\beta_j.
\]
Here \(r=\operatorname{sech} L\), and all sums are inside
the chosen component. Any positive contact with a retained wall
in another component adds at least \(1/4\) to the lower bound
for \(q\). These statements follow from orthogonality between
components and inverse positivity upon deleting \(i\).
The identity for \(1/d_i\) follows by taking the product of
the spatial part with \(U_i\).

The \(a_j\) are positive. At least one term in the first
parenthesis must be positive and each positive \(\beta\)
is at least \(1/2\). Thus
\[
 M_i=\frac{2}{d_i\min(1,\min_{j\ne i}a_j)}
 \quad\text{bounds }\ell\text{ from above}.
\]
For a disjoint opening \(\beta_i>1\) we have the stronger
bound \(c_i=1/d_i\). On this event put
\[
   L(q_0,h)=\frac{\sqrt{(1-q_0)_+}}{d_i(1+h)} .
\]
Whenever \(q\ge q_0\) and \(\sum a_j\beta_j\ge h\), it
follows that \(r\le L(q_0,h)\). In particular a positive
retained contact \(j\) requires
\(r\le R_j=L(D_j/4,a_j/2)\).

## What can cost more than a single simple contact?

Let \(R\) be the maximum of zero and the following numbers
over all choices of the indicated indices.

* For a retained contact of label at least four take
  \(L(D_j/2,a_j/\sqrt2)\).
* For two different contacts take
  \(L((D_j+D_k)/4,(a_j+a_k)/2)\).
* When another component is present take \(L(1/4,0)\).

For a disjoint opening with \(r>R\), there can only be
zero or one positive retained contact and any such contact
has label three in this component. Hence
\[
  E_i=\ell-r-\sum_{j\ne i}
                (2-\sqrt{(4-D_j)_+})b_j=0 .
\]
Indeed in the positive case \(b_j=\ell/2\) and
\(r=\ell\sqrt{1-D_j/4}\). In all cases \(E_i\le\ell\).
Similarly \(\ell-r=0\) for a disjoint opening with
\(r>\max(R,\max_jR_j)\).

More generally, let \(J\) be any nonempty set of retained
indices in the component. There are at most
\(s=\min(|J|,\deg(i))\) active contacts in \(J\), because
there is at most one in each of the components after deletion.
Thus \(\sum_{j\in J} b_j/s\le\ell\), and for a disjoint opening
this sum vanishes when \(r>\max_{j\in J}R_j\).

## Three choices in one linear inequality

In each of the three comparisons above let \(B\) be the
quantity bounded by \(\ell\), and \(R_*\) the corresponding
threshold. Write \(D\) for the indicator of a disjoint
opening. Then for any nonnegative function \(P\) with
\(P\ge1\) for \(0<r\le R_*\),
\[
             B\ \le\ M_i(1-D)+c_i P .
\]
The row for \(R_*=0\) uses \(P=0\). At positive thresholds
one may use
\[
             P=\frac{(r-u)^2}{(R_*-u)^2},\qquad u>R_* .
\]
Its integral uses \(r=1-2Y\) and \(r^2=1-t^2\) in the
original edge variables, in pointwise notation. For an
additional estimate put \(w=\tanh(L/2)\) and
\(z=\sqrt{(1-R_*)/(1+R_*)}\). Use the polynomial numerator
from the [length comparison](compact_contact_spectrum.md#detecting-the-length-of-a-single-edge)
with \(0\le a<b<z,\ a+b>1-ab\). For its positive
coefficient \(\lambda\), take
\[
          P=\frac{4(w-a)^2(w-b)^2(1+\lambda w)}
                   {(1+w^2)^2(z-a)^2(z-b)^2(1+\lambda z)} .
\]
Indeed \(r\le R_*\) implies \(w\ge z\), and
\((1+w^2)^2\le4\). This argument is valid for every choice of
the two anchors. The parent rational moment solution helps choose
them. The bounds use no assumption on its support.

In the [implementation](compact_contact_budget.py) the mass
of \(D\) is the sum of the disjoint wall masses on the appropriate
axis of every occurrence of the component. The total mass is
the original component count. This replaces \(1-D\) by their
difference and preserves the same actual lift. Thresholds,
\(M_i,c_i\) and the coefficients of the \(b_j\) in the subtraction
are rounded upward. For \(z\) round downward. Enclose \(b_j\) as
in the contact calculation and use the appropriate endpoint of
each linear form. The measured eight-dimensional check also
computes each \(b_j\) directly from the original normals and
checks the double-root identity with rational half tangents.
The checks and the whole argument require independent review.

## A tighter joint comparison

One may use the same upper bounds when checking the
[simultaneous contact test](compact_contact_spectrum.md).
Let \(Q(w)\) denote the double-root expression with anchors
\(a<b\) and coefficient \(\lambda\) there. For \(\epsilon>0\)
an upper bound for the indicator of \(|w-b|\ge\epsilon\) is
\[
 \frac{2}{(t(b)-t(a))^2}
 \left((t(w)-t(b))^2+
       \frac{4r(a)^2}{1+\lambda a}\frac{Q(w)}{\epsilon^2}\right),
 \qquad r(a)=\frac{1-a^2}{1+a^2}.
\]
If \(w<a\), the first term already suffices. Otherwise use
\[
    (t(w)-t(a))^2 =
    \frac{4(1-aw)^2(w-a)^2}{(1+a^2)^2(1+w^2)^2} .
\]
For \(w\ge a\) outside the interval the second term dominates
this square. Twice the sum of the two squares is at least the
squared separation. This proves the estimate also at \(w=a\).

Inside the interval let \(s>0\) be a lower bound on \(r\).
If \(s>R\) as computed above, every exception to the list of
pure and single simple contacts has a finite opening. Charge
at most the finite mass. Otherwise use the original estimate
\(64E_i/s\) with an upper estimate for \(E_i\). In the remaining
list charge an active contact \(j\) by
\(\sqrt{(4-D_j)_+}\, b_j/s\) since \(r\le\sqrt{4-D_j}\,b_j\).
Round the square root upward. For two axes cover all the
admissible pairs from those two finite lists as in the
simultaneous test. Add the two missed-interval estimates, the
two exception estimates and the cost of the covering contacts.
At least one unit of mass is accounted for on each actual
occurrence. Thus this sum must dominate the component
mass recorded in the incident frames. Using these occurrences
also accommodates the inherited zero-gap reference with empty
frames. Each proposed width and covering set is checked on the
full intervals before using the row.
