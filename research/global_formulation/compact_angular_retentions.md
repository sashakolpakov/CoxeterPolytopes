# Retaining a component along an edge

Choose one centre throughout the chamber. If the normal diagram
at a vertex contains an \(H_4\), say, imagine going along each
edge that keeps those four walls. At the other endpoint none
of the four can be joined to the new wall by a bond. They
are still an \(H_4\) component, because no larger spherical
diagram has such a subdiagram. This gives an especially simple
identity. Within this class of directed edges, the sum of the
squared heights at the first ends equals that at the reverse ends.
The argument also works when a component can change, by counting
it on the diagram of the edge itself.

The application is to compact chambers in dimension nine or ten.
All labels and disjoint distances are allowed. The edge argument
does not require the faces defined by retaining the walls to be
Coxeter chambers.

## What the other directions cost

Let \(H,J\) be the two heights on an oriented edge of length
\(L\), and \(X,Y\) the corresponding heights on the two unit
duals. Put \(y=\tanh^2 L\). Use a single comparison at \(s=3/2\),
\[
 W=\frac{3X^2+2Y^2}{5}\ \ge\ H^2 g(y),
 \qquad g(y)=\frac{6y}{25-15y}.
\]
Indeed \(H\tanh L=X+Y/\cosh L\), by addition along the
edge, so Cauchy gives \(H^2 y\le (sX^2+Y^2)(1/s+1-y)\).
At \(y=1/2\) the price is \(6/35\).

At any vertex and for **any** \(k\) of its directions use
the lower bound
\[
               \sum_{i\in A} W_i\ \ge\ b_k H^2,
                   \qquad |A|=k.                              \tag{1}
\]
Here \(b_k\) is a lower estimate on the sum of the \(k\)
smallest values of \(g(\min(y_i,1/2))\). Use the
[short groups](compact_angular_half.md) and their
[ordered lists](compact_angular_prefix.md) with two subdivisions
for a variable cost. Visit every allowed initial segment of
length at most three. For a shorter segment include its price
if the list stops there. At length three take the least lower
price among the groups which can still follow, capped at
\(1/2\), for each remaining direction. This covers both stopping
and continuing. The bounds from the earlier groups on their
own marks and the other directions remain in force.

Keep the number of components \(c\), and optionally one or two known occurrences.
Denote the resulting bounds by \(b_{c,k}\), \(b_{c,T,k}\)
and \(b_{c,T,D,k}\). In the last case \(T=D\) reserves
two occurrences. A list requires at least the greatest of
the separate multiplicities of each type among its groups.
Forget dihedral labels at least five after taking the group
bounds. If the available rank cannot fill the other components,
discard this option. Within each compulsory type use the
[forced group size tests](compact_angular_bounds.md) on the
number of speeds below each threshold. One may grant the
unassigned components their full rank at each threshold.
Increase each coordinate of the sorted lower list to the stronger
of the two lower bounds. A coordinatewise larger list with
the same compulsory multiplicities can be omitted in taking
the minimum. All roundings of the prices are downwards.
No claim about attainment of the minima is used.

## Two observations on each ordered pair

At each occurrence of \(T\) and a second distinct occurrence
of \(D\), record
\[
     A_{T,D}=\sum_{i\in T} X_i^2,\qquad
     B_{T,D}=\sum_{i\in T} Y_i^2 .
\]
Sum these with the usual normalization, keeping \(c,T,D\).
The totals of these observations over \(D\), with weights
one and \(|D|\), are \(c-1\) and \(n-|T|\) times the
corresponding original totals on \(T\). Bound the first by
the [two comparisons with the component energy](compact_angular_perspective.md),
using the energy on the same ordered pair. For (1) on \(T\)
and on \(T\cup D\) reserve both occurrences.
Here the list for a union is indexed by distinct occurrences
even if the types agree.

For any type \(U\), let \(m_U(T-i)\) be the multiplicity of
\(U\) in the forest left from \(T\) after deleting \(i\).
On deleting \(i\) at a vertex, an occurrence of \(U\) either
survives unchanged outside \(T\) or occurs inside \(T-i\).
The retaining diagram is the same at the two ends of each
edge. Consequently
\[
 \sum_{c,T}(A_{T,U}-B_{T,U})+
 \sum_{c,T}\sum_{i\in T} m_U(T-i)
          (X_{c,T,i}^2-Y_{c,T,i}^2)=0,                       \tag{2}
\]
where the final two symbols denote the original sums of squares.
The common dihedral pool is respected under deletion, since
a proper nonempty subset of any such component is an isolated node.
A face comparison for an \(H_4\) uses just the first term.

## Avoiding a subset list in the LP

Apply (1) inside \(T\), and also with all the directions
outside \(T\) included. The latter add
\(\sum_{D}(3A_{D,T}+2B_{D,T})/5\) to every left hand side
and \(n-|T|\) to the index of the price.
For fixed \(c,T\) let \(w_i\) be the integrated \(W_i\).
The least sum of \(k\) of these numbers is
\[
           \max_t \left( kt-\sum_{i\in T}(t-w_i)_+ \right).
\]
Every expression on the right is a lower bound on every
\(k\)-sum. Equality is attained at the \(k\)-th smallest
\(w_i\). This is an identity on the integrated values. No
ordering common to different vertices is needed. The LP uses
nonnegative variables for \(t\) and the positive parts in the
larger ranks. One may take the parts at most \(t\) and impose
\((|T|-k+1)t\le\sum w_i\) by this choice of \(t\).

## Sharing the price of the other components

For a fixed occurrence of \(T\) start with \(b_{c,T,k}\).
While increasing the price \(q\) to the largest of the available
pair bounds, call another type \(D\) eligible at level \(q\) if
\(b_{c,T,D,k}\ge q\). The actual vertex needs to pay up to
the highest level for which another eligible occurrence is
present. We use the same energies as in the parent model.
Write \(a\) for the least rank among the eligible types.
There are at most
\[
 M_q=\min\left(c-1,
     \left\lfloor\frac{n-|T|-(c-1)}{a-1}\right\rfloor\right)
\]
eligible occurrences outside \(T\), dropping the second bound
when \(a=1\). Indeed each takes at least \(a-1\) of the rank
remaining after allowing one for each occurrence.

Integrate the following expression with respect to \(q\) and
add the result to \(b_{c,T,k}H^2\),
\[
            \sum_{\text{eligible }D\ne T}
                     \left(e_D+e_T/M_q\right).
\]
Here \(D\ne T\) distinguishes occurrences. This expression is
at most \(H^2\) at every level and vanishes above the highest
price that must be paid. The integral is a finite sum on
intervals between consecutive prices. It uses precisely the
two energy observations on each ordered pair. Use these
bounds in (1) with \(T\) specified.

For the whole vertex at \(k=n\), start with
\(\sum_T b_{c,T,n}(e_T+\delta/c)\) summed over occurrences.
The \(\delta\) terms are available by subtracting all the
energies on vertices with that specified occurrence. At each
\(T\) use the same integral for the additional price, now
keeping only the \(e_T/M_q\) term. Indeed the maximum price
at the vertex applies to every energy. This gives one linear
inequality at each component count. We use no ordering of
the directions in different occurrences.

The [check](../../scripts/check_compact_angular_retentions.py)
reconstructs the prices, tests the bounds on the measured
groups, and checks both orientations against the original
axis measurements on the compact example in dimension eight.
This is a lift check. Independent review is pending.
